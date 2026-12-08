// Loads the built page in jsdom and checks it against the builder's TSV tables.
const fs = require('fs'), path = require('path'), { JSDOM } = require('jsdom');
const out = process.argv[2] || path.join(__dirname, '..', 'out');
const tsv = f => { const [h, ...r] = fs.readFileSync(path.join(out, f), 'utf8').replace(/\n$/, '').split('\n').map(l => l.split('\t')); return r.map(x => Object.fromEntries(h.map((k, i) => [k, x[i]]))); };
const FREEZE = 'freeze_579', inFreeze = r => r.species_set === FREEZE;
const statusAll = tsv('deposition_status.tsv'), mismAll = tsv('version_mismatches.tsv'), refacc = tsv('reference_accessions.tsv');
const refs = [...new Set(statusAll.map(r => r.reference))];
const statusOf = ref => statusAll.filter(r => r.reference === ref && inFreeze(r)), mismOf = ref => mismAll.filter(r => r.reference === ref && inFreeze(r));
const status = statusOf('freeze_table'), mism = mismOf('freeze_table');
const extra = [...new Set(statusAll.filter(r => !inFreeze(r)).map(r => r.assembly_id))];       // species that only a table has
const errors = [];
const html = fs.readFileSync(path.join(out, 'index.html'), 'utf8');
const dom = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://genomeark.s3.amazonaws.com/downstream_analyses/repeats/tracker/index.html' });
dom.window.addEventListener('error', e => errors.push('page error: ' + e.message));
const w = dom.window, d = w.document, ok = (c, m) => { console.log((c ? 'PASS ' : 'FAIL ') + m); if (!c) process.exitCode = 1; };
const setRef = id => { const r = d.querySelector('input[name=ref][value=' + id + ']'); r.checked = true; r.dispatchEvent(new w.Event('change')); };
const ev = (sel, type, val) => { const e = d.querySelector(sel); if (val !== undefined) e.value = val; e.dispatchEvent(new w.Event(type)); };
const ROWS = '#grid tbody tr:not(.xsep):not(.xrow)', XROWS = '#grid tbody tr.xrow';            // the freeze assemblies; the species kept apart
const nrow = sel => d.querySelectorAll(sel).length;
const nsp = new Set(status.map(r => r.assembly_id)).size;
const usableSets = ref => { const o = {}; for (const r of statusOf(ref)) { o[r.product] = o[r.product] || new Set(); if (r.status === 'direct' || r.status === 'equivalent') o[r.product].add(r.assembly_id); } return o; };
const pageCounts = sets => { const bad = []; d.querySelectorAll('tr.prow').forEach(tr => { const p = tr.dataset.p, n = +tr.querySelector('.nok').textContent; if (n !== (sets[p] || new Set()).size) bad.push(p + ' page=' + n + ' tsv=' + (sets[p] || new Set()).size); }); return bad; };
const set = ['rm2_out', 'edta_gff', 'pantera_out'], all = [...new Set(status.map(r => r.assembly_id))];
const nsetOf = sets => all.filter(a => set.every(p => sets[p] && sets[p].has(a))).length;

ok(errors.length === 0, 'no script error ' + errors.join('; '));
// the page opens on the first reference of the switch
{
  const first = d.querySelector('input[name=ref]'), checked = d.querySelector('input[name=ref]:checked');
  ok(refs.length >= 5 && first.value === refs[0] && checked && checked.value === refs[0] && refs[0] === 'publication', 'a page without a hash opens on the publication reference, first of ' + refs.length + ' references');
  ok(refs.every(r => d.querySelector('input[name=ref][value=' + r + ']')) && !!d.querySelector('input[name=ref][value=by_version]'), 'the switch lists every reference of the tables, then the view without a reference');
}
// every reference: counts on the page against the tables
{
  const bad = [];
  for (const ref of refs) {
    setRef(ref);
    const sets = usableSets(ref);
    const b = pageCounts(sets);
    if (b.length) bad.push(ref + ' usable: ' + b.join(', '));
    if (+d.querySelector('#kset').textContent !== nsetOf(sets)) bad.push(ref + ' tool-set KPI');
    if (nrow('#mt tr') - 1 !== mismOf(ref).length) bad.push(ref + ' mismatch rows page=' + (nrow('#mt tr') - 1) + ' tsv=' + mismOf(ref).length);
    if (nrow(ROWS) !== nsp || nrow(XROWS) !== extra.length) bad.push(ref + ' grid rows ' + nrow(ROWS) + '+' + nrow(XROWS));
  }
  ok(d.querySelectorAll('tr.prow').length > 0 && bad.length === 0, 'every reference: usable counts, tool-set KPI, mismatch rows and grid rows match the tables ' + bad.join('; '));
}
// the species that only the publication table has: a block of their own, in no count
{
  setRef('publication');
  const trs = [...d.querySelectorAll('#grid tbody tr')], sep = trs.findIndex(tr => tr.classList.contains('xsep'));
  ok(extra.length === 2 && sep === nsp && trs.slice(sep + 1).every(tr => tr.classList.contains('xrow')) && trs.slice(0, sep).every(tr => !extra.includes(tr.cells[0].textContent)),
    'the ' + extra.length + ' publication-only species form a block below the ' + nsp + ' freeze assemblies, under a separator');
  ok(/not in the 579-species freeze/.test(trs[sep].textContent) && [...d.querySelectorAll(XROWS)].map(tr => tr.cells[0].textContent).sort().join() === [...extra].sort().join(), 'the block carries its heading and holds ' + extra.join(', '));
  d.querySelector('#grid th.s[data-k=length]').dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
  const trs2 = [...d.querySelectorAll('#grid tbody tr')];
  ok(nrow(ROWS) === nsp && trs2.findIndex(tr => tr.classList.contains('xsep')) === nsp && trs2.slice(nsp + 1).every(tr => tr.classList.contains('xrow')), 'sorting keeps all rows and never mixes the two blocks');
  ok(/^\s*579\b/.test(d.querySelector('.kpi b').textContent) && /\+ 2 publication-only/.test(d.querySelector('.kpi').textContent), 'the assembly count is 579, with "+ 2 publication-only" beside it');
  setRef('freeze_table');
  ok([...d.querySelectorAll(XROWS)].every(tr => /not in this reference/.test(tr.textContent) && !tr.querySelector('td.c')), 'under a reference without an accession for them, their rows read "not in this reference"');
}
// from here on the freeze-table reference
const bestOk = usableSets('freeze_table'), nset = nsetOf(bestOk);
ok(nrow(ROWS) === nsp, 'grid has ' + nsp + ' assembly rows');
ok(+d.querySelector('#kset').textContent === nset, 'core-set KPI = ' + nset);
// filter by complete set
ev('#ff', 'change', 'set_ok');
ok(nrow(ROWS) === nset, 'filter "tool set complete" lists ' + nset + ' rows');
ev('#ff', 'change', '');
// search
ev('#q', 'input', 'black goby');
ok(nrow(ROWS) === 1 && nrow(XROWS) === 0, 'search "black goby" gives 1 row');
ev('#q', 'input', '');
// library and legacy columns toggle
const ncol0 = d.querySelectorAll('#grid thead th.p').length;
const lib = d.querySelector('input.tier[value=library]'); lib.checked = true; lib.dispatchEvent(new w.Event('change'));
ok(d.querySelectorAll('#grid thead th.p').length > ncol0, 'library columns appear when toggled');
// drawer
const cell = d.querySelector('#grid td.c:not(.absent)'); cell.dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
ok(d.querySelector('#drawer').classList.contains('on') && d.querySelectorAll('#drawer .rec').length >= 2, 'clicking a cell opens the detail panel');
ok(d.querySelectorAll('#drawer #dref dt').length === refs.length + 1 && /selected reference/.test(d.querySelector('#dref').textContent), 'the detail panel lists the accession of every reference and of the Cactus alignment');
// ported runs: run_on is the accession of the run, not the one in the file name, and the page says so
{
  const ported = statusAll.filter(r => r.relation === 'ported'), inName = r => (r.url.split('/').pop().match(/GC[AF]_\d{9}\.\d+/) || [])[0];
  const bad = ported.filter(r => r.status === 'direct' || r.tool !== 'rm2' || inName(r) === r.run_on || !/ported_runs\.tsv/.test(r.note));
  ok(bad.length === 0, 'ported runs: each of the ' + ported.length + ' rows with the relation "ported" is an RM2 file that is not direct, gives another run accession than its file name and cites the manifest ' + bad.slice(0, 3).map(r => r.reference + '/' + r.assembly_id).join(', '));
  ok(/ported_runs\.tsv/.test((d.querySelector('#portdef') || {}).textContent || ''), 'ported runs: the Definitions tab describes them');
  const p = ported.find(r => r.product === 'rm2_out' && inFreeze(r));
  if (p) {
    setRef(p.reference); ev('#q', 'input', p.assembly_id);
    const tr = [...d.querySelectorAll(ROWS)].find(x => x.cells[0].textContent === p.assembly_id);
    tr.querySelector('td.c[data-p=rm2_out]').dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
    const t = d.querySelector('#drawer').textContent;
    ok(t.includes(p.run_on) && /ported run/.test(t), 'ported runs: the detail panel of ' + p.assembly_id + ' gives the run accession ' + p.run_on + ' and names the port');
    ev('#q', 'input', ''); setRef('freeze_table');
  } else console.log('SKIP ported runs: this build has no ported RM2 .out, so the detail panel was not checked');
}
// References tab against reference_accessions.tsv and deposition_status.tsv
{
  const F = refacc.filter(inFreeze), bad = [];
  const nv = {}; F.forEach(r => nv[r.distinct_versions_across_references] = (nv[r.distinct_versions_across_references] || 0) + 1);
  d.querySelectorAll('#refnver tr[data-n]').forEach(tr => { if (+tr.cells[1].textContent !== (nv[tr.dataset.n] || 0)) bad.push('versions ' + tr.dataset.n); });
  if ([...d.querySelectorAll('#refnver tr[data-n]')].reduce((a, tr) => a + +tr.cells[1].textContent, 0) !== nsp) bad.push('versions total');
  ok(nrow('#refnver tr[data-n]') > 0 && bad.length === 0, 'References tab: assemblies by number of distinct versions match reference_accessions.tsv ' + bad.join(', '));
  const badv = [], KEY = { same: 'same', equivalent: 'equivalent', near_equivalent: 'near_equivalent', partial: 'partial', not_comparable: 'not_comparable', unknown: 'unknown', none: '' };
  for (const sel of refs) {
    setRef(sel);
    d.querySelectorAll('#refvs tr[data-ref]').forEach(tr => {
      const o = tr.dataset.ref, col = o + '_compared_with_' + sel;
      let tot = 0;
      tr.querySelectorAll('td[data-k]').forEach(td => { const n = F.filter(r => r[col] === KEY[td.dataset.k]).length; tot += +td.textContent; if (+td.textContent !== n) badv.push(sel + '/' + o + '/' + td.dataset.k + ' page=' + td.textContent + ' tsv=' + n); });
      if (tot !== nsp) badv.push(sel + '/' + o + ' total ' + tot);
    });
    if (nrow('#refvs tr[data-ref]') !== refs.length) badv.push(sel + ' rows');
    const dis = F.filter(r => +r.distinct_versions_across_references > 1).length;
    if (nrow('#refdis tr:not(.xsep):not(.xrow)') - 1 !== dis) badv.push(sel + ' disagreeing assemblies page=' + (nrow('#refdis tr') - 1) + ' tsv=' + dis);
  }
  ok(badv.length === 0, 'References tab: each reference and the Cactus accession against the selected one, for every selection, match reference_accessions.tsv ' + badv.slice(0, 6).join(', '));
  const badu = [];
  for (const ref of refs) { const sets = usableSets(ref);
    d.querySelectorAll('#refuse tr[data-p]').forEach(tr => { const p = tr.dataset.p, n = +tr.querySelector('td[data-ref=' + ref + ']').textContent, want = p === 'set' ? nsetOf(sets) : (sets[p] || new Set()).size; if (n !== want) badu.push(ref + ' ' + p + ' page=' + n + ' tsv=' + want); }); }
  ok(nrow('#refuse tr[data-p]') > 3 && badu.length === 0, 'References tab: usable deposits per product and reference match deposition_status.tsv ' + badu.join(', '));
  ev('#rfl', 'change', 'Birds');
  const birds = F.filter(r => +r.distinct_versions_across_references > 1 && r.lineage === 'Birds').length;
  ok(nrow('#refdis tr') - 1 === birds, 'References tab: the lineage filter lists the ' + birds + ' birds where the references disagree');
  ev('#rfl', 'change', '');
  setRef('publication'); ev('#rfr', 'change', 'ucsc');
  const pu = F.filter(r => r.ucsc_accession && r.publication_accession && r.ucsc_version !== r.publication_version).length;
  ok(nrow('#refdis tr') - 1 === pu, 'References tab: the reference filter lists the ' + pu + ' assemblies where UCSC serves another version than the publication table');
  ev('#rfr', 'change', '');
  ok(refs.every(r => /\d{4}-\d{2}-\d{2}|this snapshot/.test(d.querySelector('#refsrc tr[data-ref=' + r + ']').cells[2].textContent)), 'References tab: every reference states the date of its copy or list');
  setRef('freeze_table');
}
// re-run lists by tool, under every reference, against rerun_lists.tsv
{
  const rer = tsv('rerun_lists.tsv');
  const tools = [...d.querySelectorAll('#rrtool option')].map(o => o.value), badr = [];
  const key = tr => tr.cells[0].textContent + '|' + tr.cells[4].textContent + '|' + tr.cells[6].textContent.replace(' ', '_');
  for (const refn of refs) {
    setRef(refn);
    for (const t of tools) {
      ev('#rrtool', 'change', t);
      for (const [f, acts] of [['all', ['rerun', 'check', 'run']], ['todo', ['rerun', 'check']], ['rerun', ['rerun']], ['run', ['run']]]) {
        ev('#rract', 'change', f);
        const rows = rer.filter(r => r.reference === refn && r.tool === t && acts.includes(r.action)), k = r => r.assembly_id + '|' + r.target_accession + '|' + r.status;
        if (rows.filter(inFreeze).map(k).sort().join(',') !== [...d.querySelectorAll('#rrt tr')].slice(1).map(key).sort().join(',')) badr.push(refn + ' ' + t + ' ' + f);
        if (rows.filter(r => !inFreeze(r)).map(k).sort().join(',') !== [...d.querySelectorAll('#rrx tr')].slice(1).map(key).sort().join(',')) badr.push(refn + ' ' + t + ' ' + f + ' publication-only');
      }
      const row = d.querySelector('#rrsum tr[data-tool=' + t + ']'), n = a => rer.filter(r => r.reference === refn && r.tool === t && r.action === a && inFreeze(r)).length;
      if (+row.querySelector('.rr-rerun').textContent !== n('rerun') || +row.querySelector('.rr-check').textContent !== n('check') || +row.querySelector('.rr-run').textContent !== n('run')) badr.push(refn + ' ' + t + ' summary');
    }
  }
  ok(tools.length >= 6 && badr.length === 0, 're-run lists: every tool, filter and reference matches rerun_lists.tsv, with the publication-only species in their own section (' + tools.length + ' tools, ' + refs.length + ' references) ' + badr.slice(0, 6).join(', '));
  ok(rer.some(r => !inFreeze(r) && r.reference === 'publication') && !rer.some(r => !inFreeze(r) && r.reference === 'freeze_table'), 're-run lists: the publication-only species are listed only under a reference that has an accession for them');
  setRef('freeze_table');
  // tool filter and tool search on the mismatch tab
  ok(nrow('#mt tr') - 1 === mism.length, 'mismatch table has ' + mism.length + ' rows');
  const toolOf = Object.fromEntries(statusAll.map(x => [x.product, x.tool]));
  const withTool = t => mism.filter(r => r.products.split(',').some(p => toolOf[p] === t)).length;
  ev('#mtool', 'change', 'edta');
  ok(nrow('#mt tr') - 1 === withTool('edta'), 'mismatch tab: the tool filter lists the ' + withTool('edta') + ' rows that involve EDTA');
  ev('#mtool', 'change', ''); ev('#mq', 'input', 'fastan');
  ok(nrow('#mt tr') - 1 === withTool('fastan'), 'mismatch tab: searching a tool name lists the ' + withTool('fastan') + ' rows that involve FasTAN');
  ev('#mq', 'input', '');
  setRef('by_version');
  ok(!d.querySelector('#rrt') && /needs a target accession/.test(d.querySelector('#rerun').textContent), 're-run lists: no list without a reference');
  setRef('freeze_table');
}
// last position of the switch: no reference, cells coloured by collection (GenBank, RefSeq, ToLID) and shaded by version
{
  const vers = tsv('accession_versions.tsv').filter(inFreeze), conf = tsv('version_conflicts.tsv').filter(inFreeze);
  setRef('by_version');
  const orph = [...d.querySelectorAll('#vorph tr')].slice(1);          // deposits that match no freeze-table assembly
  ok(nrow(ROWS) === nsp + orph.length && nrow(XROWS) === extra.length, 'no reference: grid has ' + nsp + ' assembly rows plus ' + orph.length + ' outside the freeze table, and the publication-only block');
  const perProd = {};
  for (const r of vers) for (const p of r.products.split(',').filter(Boolean)) (perProd[p] = perProd[p] || new Set()).add(r.assembly_id);
  const bad3 = [];
  d.querySelectorAll('tr.vprow').forEach(tr => {
    const p = tr.dataset.p, n = +tr.querySelector('.nv').textContent, name = tr.cells[0].textContent;
    const o = orph.filter(x => [...x.querySelectorAll('.chip')].some(c => c.textContent === name)).length, t = (perProd[p] || new Set()).size;
    if (n !== t + o) bad3.push(p + ' page=' + n + ' tsv=' + t + '+' + o);
  });
  ok(d.querySelectorAll('tr.vprow').length > 0 && bad3.length === 0, 'no reference: assemblies per product match accession_versions.tsv ' + bad3.join(', '));
  // collection of each cell against the run accessions of deposition_status.tsv
  const badc = [];
  for (const [pid, coll, pre] of [['edta_gff', 'gcf', 'GCF_'], ['edta_gff', 'gca', 'GCA_'], ['rm2_out', 'gca', 'GCA_'], ['pantera_out', 'gcf', 'GCF_']]) {
    const want = new Set(status.filter(r => r.product === pid && r.run_on.startsWith(pre)).map(r => r.assembly_id)).size;
    const col = [...d.querySelectorAll('#grid thead th.p')].findIndex(th => th.dataset.k === 'p:' + pid);
    const got = [...d.querySelectorAll(ROWS)].filter(tr => tr.querySelector('a.sp') && (tr.cells[5 + col].dataset.c || '').split(' ').includes(coll)).length;
    if (got !== want) badc.push(pid + ' ' + coll + ' page=' + got + ' tsv=' + want);
  }
  ok(badc.length === 0, 'no reference: GenBank and RefSeq cells match the run accessions of deposition_status.tsv ' + badc.join(', '));
  const nmulti = new Set(vers.filter(r => +r.versions_with_deposits > 1).map(r => r.assembly_id)).size;
  ok(+d.querySelector('#kmulti').textContent === nmulti, 'no reference: ' + nmulti + ' assemblies have deposits on several versions');
  ok(nrow('#vc tr') - 1 === conf.length, 'no reference: conflict table has ' + conf.length + ' rows');
  ok([...d.querySelectorAll('#vc td.why')].every(td => td.textContent.length > 40), 'no reference: every conflict row carries an explanation');
  ev('#ff', 'change', 'v_multi');
  ok(nrow(ROWS) === nmulti && d.querySelectorAll('#grid tbody tr.multi').length === nmulti, 'no reference: the filter lists the ' + nmulti + ' assemblies with several versions');
  d.querySelector('#grid tbody tr.multi td.c:not(.absent)').dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
  ok(d.querySelector('#drawer').classList.contains('on') && /How the versions differ/.test(d.querySelector('#drawer').textContent), 'no reference: clicking a cell opens the versions of the assembly and their differences');
  setRef('freeze_table');
  ok(+d.querySelector('#kset').textContent === nset && nrow(ROWS) === nsp && d.querySelector('#ff').options.length === 7, 'switching back from the view without a reference restores the freeze-table page');
}
// live listing (same-origin situation emulated: node fetch has no CORS)
w.fetch = (...a) => fetch(...a);
(async () => {
  d.querySelector('#livebtn').click();
  for (let i = 0; i < 120 && /Listing/.test(d.querySelector('#live').textContent); i++) await new Promise(r => setTimeout(r, 500));
  const t = d.querySelector('#live').textContent; console.log('live: ' + t.slice(0, 140));
  ok(/object\(s\) modified after this snapshot/.test(t), 'live listing parses the S3 response');
  ok(errors.length === 0, 'no script error at end ' + errors.join('; '));
})();
// the same page served from another origin (GitHub Pages): no live button, no script error; addresses written before the change
{
  const errs = [];
  const open = hash => { const x = new JSDOM(html, { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://example.github.io/tracker/' + hash }); x.window.addEventListener('error', e => errs.push(e.message)); return x.window.document; };
  const d2 = open('');
  ok(errs.length === 0 && !d2.querySelector('#livebtn') && d2.querySelectorAll(ROWS).length === nsp, 'page served from another origin renders without the live button');
  const sel = hash => (open(hash).querySelector('input[name=ref]:checked') || {}).value;
  ok(sel('#assemblies;freeze_table') === 'freeze_table' && sel('#rerun;most_used') === 'most_used' && sel('#overview;by_version') === 'by_version' && sel('#refs;ucsc') === 'ucsc' && sel('#overview') === 'publication' && errs.length === 0,
    'addresses with freeze_table, most_used, by_version and the new references open on that reference; an address without one opens on publication');
}
