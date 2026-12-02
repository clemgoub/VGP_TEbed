// Loads the built page in jsdom and checks it against the builder's TSV tables.
const fs = require('fs'), path = require('path'), { JSDOM } = require('jsdom');
const out = process.argv[2] || path.join(__dirname, '..', 'out');
const tsv = f => { const [h, ...r] = fs.readFileSync(path.join(out, f), 'utf8').trim().split('\n').map(l => l.split('\t')); return r.map(x => Object.fromEntries(h.map((k, i) => [k, x[i]]))); };
const statusAll = tsv('deposition_status.tsv'), mismAll = tsv('version_mismatches.tsv'), refv = tsv('reference_versions.tsv');
const status = statusAll.filter(r => r.reference === 'freeze_table'), mism = mismAll.filter(r => r.reference === 'freeze_table');
const errors = [];
const dom = new JSDOM(fs.readFileSync(path.join(out, 'index.html'), 'utf8'), { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://genomeark.s3.amazonaws.com/downstream_analyses/repeats/tracker/index.html' });
dom.window.addEventListener('error', e => errors.push('page error: ' + e.message));
const w = dom.window, d = w.document, ok = (c, m) => { console.log((c ? 'PASS ' : 'FAIL ') + m); if (!c) process.exitCode = 1; };
const nsp = new Set(status.map(r => r.assembly_id)).size;
ok(errors.length === 0, 'no script error ' + errors.join('; '));
ok(d.querySelectorAll('#grid tbody tr').length === nsp, 'grid has ' + nsp + ' assembly rows');
// usable counts per product: page vs TSV (best record per assembly and product)
const bestOk = {};
for (const r of status) { const k = r.product; bestOk[k] = bestOk[k] || new Set(); if (r.status === 'direct' || r.status === 'equivalent') bestOk[k].add(r.assembly_id); }
let bad = [];
d.querySelectorAll('tr.prow').forEach(tr => { const p = tr.dataset.p, n = +tr.querySelector('.nok').textContent; if (n !== (bestOk[p] || new Set()).size) bad.push(p + ' page=' + n + ' tsv=' + (bestOk[p] || new Set()).size); });
ok(d.querySelectorAll('tr.prow').length > 0 && bad.length === 0, 'usable counts per product match deposition_status.tsv ' + bad.join(', '));
// tool-set KPI vs TSV
const set = ['rm2_out', 'edta_gff', 'pantera_out'], all = [...new Set(status.map(r => r.assembly_id))];
const nset = all.filter(a => set.every(p => bestOk[p] && bestOk[p].has(a))).length;
ok(+d.querySelector('#kset').textContent === nset, 'core-set KPI = ' + nset);
// filter by complete set
d.querySelector('#ff').value = 'set_ok'; d.querySelector('#ff').dispatchEvent(new w.Event('change'));
ok(d.querySelectorAll('#grid tbody tr').length === nset, 'filter "tool set complete" lists ' + nset + ' rows');
d.querySelector('#ff').value = ''; d.querySelector('#ff').dispatchEvent(new w.Event('change'));
// search
d.querySelector('#q').value = 'black goby'; d.querySelector('#q').dispatchEvent(new w.Event('input'));
ok(d.querySelectorAll('#grid tbody tr').length === 1, 'search "black goby" gives 1 row');
d.querySelector('#q').value = ''; d.querySelector('#q').dispatchEvent(new w.Event('input'));
// library and legacy columns toggle
const ncol0 = d.querySelectorAll('#grid thead th.p').length;
const lib = d.querySelector('input.tier[value=library]'); lib.checked = true; lib.dispatchEvent(new w.Event('change'));
ok(d.querySelectorAll('#grid thead th.p').length > ncol0, 'library columns appear when toggled');
// mismatch table
ok(d.querySelectorAll('#mt tr').length - 1 === mism.length, 'mismatch table has ' + mism.length + ' rows (page ' + (d.querySelectorAll('#mt tr').length - 1) + ')');
// drawer
const cell = d.querySelector('#grid td.c:not(.absent)'); cell.dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
ok(d.querySelector('#drawer').classList.contains('on') && d.querySelectorAll('#drawer .rec').length >= 2, 'clicking a cell opens the detail panel');
// sort
d.querySelector('#grid th.s[data-k=length]').dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
ok(d.querySelectorAll('#grid tbody tr').length === nsp, 'sorting keeps all rows');
// reference switch: most used version
{
  const radio = d.querySelector('input[name=ref][value=most_used]'); radio.checked = true; radio.dispatchEvent(new w.Event('change'));
  const st2 = statusAll.filter(r => r.reference === 'most_used'), ok2 = {};
  for (const r of st2) { ok2[r.product] = ok2[r.product] || new Set(); if (r.status === 'direct' || r.status === 'equivalent') ok2[r.product].add(r.assembly_id); }
  const bad2 = [];
  d.querySelectorAll('tr.prow').forEach(tr => { const p = tr.dataset.p, n = +tr.querySelector('.nok').textContent; if (n !== (ok2[p] || new Set()).size) bad2.push(p + ' page=' + n + ' tsv=' + (ok2[p] || new Set()).size); });
  ok(bad2.length === 0, 'most-used reference: usable counts per product match deposition_status.tsv ' + bad2.join(', '));
  const mm2 = mismAll.filter(r => r.reference === 'most_used').length;
  ok(d.querySelectorAll('#mt tr').length - 1 === mm2, 'most-used reference: mismatch table has ' + mm2 + ' rows');
  const nd = refv.filter(r => r.same_version === 'no').length;
  ok(d.querySelectorAll('#refdiff tr').length - 1 === nd, 'table of differing references has ' + nd + ' rows');
  ok(d.querySelectorAll('#grid tbody tr').length === nsp, 'most-used reference: grid keeps ' + nsp + ' rows');
  const back = d.querySelector('input[name=ref][value=freeze_table]'); back.checked = true; back.dispatchEvent(new w.Event('change'));
  ok(+d.querySelector('#kset').textContent === nset, 'switching back restores the freeze-table counts');
}
// re-run lists by tool, under both references, against rerun_lists.tsv
{
  const rer = tsv('rerun_lists.tsv'), ev = (sel, type, val) => { const e = d.querySelector(sel); if (val !== undefined) e.value = val; e.dispatchEvent(new w.Event(type)); };
  const tools = [...d.querySelectorAll('#rrtool option')].map(o => o.value), badr = [];
  for (const refn of ['freeze_table', 'most_used']) {
    const radio = d.querySelector('input[name=ref][value=' + refn + ']'); radio.checked = true; radio.dispatchEvent(new w.Event('change'));
    for (const t of tools) {
      ev('#rrtool', 'change', t);
      for (const [f, acts] of [['all', ['rerun', 'check', 'run']], ['todo', ['rerun', 'check']], ['rerun', ['rerun']], ['run', ['run']]]) {
        ev('#rract', 'change', f);
        const want = rer.filter(r => r.reference === refn && r.tool === t && acts.includes(r.action)).map(r => r.assembly_id + '|' + r.target_accession + '|' + r.status).sort().join(',');
        const got = [...d.querySelectorAll('#rrt tr')].slice(1).map(tr => tr.cells[0].textContent + '|' + tr.cells[4].textContent + '|' + tr.cells[6].textContent.replace(' ', '_')).sort().join(',');
        if (want !== got) badr.push(refn + ' ' + t + ' ' + f);
      }
      const row = d.querySelector('#rrsum tr[data-tool=' + t + ']'), n = a => rer.filter(r => r.reference === refn && r.tool === t && r.action === a).length;
      if (+row.querySelector('.rr-rerun').textContent !== n('rerun') || +row.querySelector('.rr-check').textContent !== n('check') || +row.querySelector('.rr-run').textContent !== n('run')) badr.push(refn + ' ' + t + ' summary');
    }
  }
  ok(tools.length >= 6 && badr.length === 0, 're-run lists: every tool, filter and reference matches rerun_lists.tsv (' + tools.length + ' tools) ' + badr.join(', '));
  const back = d.querySelector('input[name=ref][value=freeze_table]'); back.checked = true; back.dispatchEvent(new w.Event('change'));
  // tool filter and tool search on the mismatch tab
  const toolOf = Object.fromEntries(statusAll.map(x => [x.product, x.tool]));
  const withTool = t => mism.filter(r => r.products.split(',').some(p => toolOf[p] === t)).length;
  ev('#mtool', 'change', 'edta');
  ok(d.querySelectorAll('#mt tr').length - 1 === withTool('edta'), 'mismatch tab: the tool filter lists the ' + withTool('edta') + ' rows that involve EDTA');
  ev('#mtool', 'change', ''); ev('#mq', 'input', 'fastan');
  ok(d.querySelectorAll('#mt tr').length - 1 === withTool('fastan'), 'mismatch tab: searching a tool name lists the ' + withTool('fastan') + ' rows that involve FasTAN');
  ev('#mq', 'input', '');
  const nv = d.querySelector('input[name=ref][value=by_version]'); nv.checked = true; nv.dispatchEvent(new w.Event('change'));
  ok(!d.querySelector('#rrt') && /needs a target accession/.test(d.querySelector('#rerun').textContent), 're-run lists: no list without a reference');
  back.checked = true; back.dispatchEvent(new w.Event('change'));
}
// third position of the switch: no reference, cells coloured by collection (GenBank, RefSeq, ToLID) and shaded by version
{
  const vers = tsv('accession_versions.tsv'), conf = tsv('version_conflicts.tsv');
  const radio = d.querySelector('input[name=ref][value=by_version]'); radio.checked = true; radio.dispatchEvent(new w.Event('change'));
  const orph = [...d.querySelectorAll('#vorph tr')].slice(1);          // deposits that match no freeze-table assembly
  ok(d.querySelectorAll('#grid tbody tr').length === nsp + orph.length, 'no reference: grid has ' + nsp + ' assembly rows plus ' + orph.length + ' outside the freeze table');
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
    const got = [...d.querySelectorAll('#grid tbody tr')].filter(tr => tr.querySelector('a.sp') && (tr.cells[5 + col].dataset.c || '').split(' ').includes(coll)).length;
    if (got !== want) badc.push(pid + ' ' + coll + ' page=' + got + ' tsv=' + want);
  }
  ok(badc.length === 0, 'no reference: GenBank and RefSeq cells match the run accessions of deposition_status.tsv ' + badc.join(', '));
  const nmulti = new Set(vers.filter(r => +r.versions_with_deposits > 1).map(r => r.assembly_id)).size;
  ok(+d.querySelector('#kmulti').textContent === nmulti, 'no reference: ' + nmulti + ' assemblies have deposits on several versions');
  ok(d.querySelectorAll('#vc tr').length - 1 === conf.length, 'no reference: conflict table has ' + conf.length + ' rows');
  ok([...d.querySelectorAll('#vc td.why')].every(td => td.textContent.length > 40), 'no reference: every conflict row carries an explanation');
  d.querySelector('#ff').value = 'v_multi'; d.querySelector('#ff').dispatchEvent(new w.Event('change'));
  ok(d.querySelectorAll('#grid tbody tr').length === nmulti && d.querySelectorAll('#grid tbody tr.multi').length === nmulti, 'no reference: the filter lists the ' + nmulti + ' assemblies with several versions');
  d.querySelector('#grid tbody tr.multi td.c:not(.absent)').dispatchEvent(new w.MouseEvent('click', { bubbles: true }));
  ok(d.querySelector('#drawer').classList.contains('on') && /How the versions differ/.test(d.querySelector('#drawer').textContent), 'no reference: clicking a cell opens the versions of the assembly and their differences');
  const back = d.querySelector('input[name=ref][value=freeze_table]'); back.checked = true; back.dispatchEvent(new w.Event('change'));
  ok(+d.querySelector('#kset').textContent === nset && d.querySelectorAll('#grid tbody tr').length === nsp && d.querySelector('#ff').options.length === 7, 'switching back from the view without a reference restores the freeze-table page');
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
// the same page served from another origin (GitHub Pages): no live button, no script error
{
  const errs = [];
  const dom2 = new JSDOM(fs.readFileSync(path.join(out, 'index.html'), 'utf8'), { runScripts: 'dangerously', pretendToBeVisual: true, url: 'https://example.github.io/tracker/' });
  dom2.window.addEventListener('error', e => errs.push(e.message));
  ok(errs.length === 0 && !dom2.window.document.querySelector('#livebtn') && dom2.window.document.querySelectorAll('#grid tbody tr').length === nsp, 'page served from another origin renders without the live button');
}
