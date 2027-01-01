// The explorer lives for one opening of the report's gated snapshot.
// It never fetches results separately or retains an earlier selection.
(function () {
  'use strict';
  const U = window.PGPUI, D = window.PGPExplorerData;
  const { add, el } = U;
  const node = (tag, name, text) => el(tag, { 'class': 'gx-' + name }, text);
  function button(name, text, action) {
    const b = node('button', name, text);
    b.type = 'button';
    b.addEventListener('click', action);
    return b;
  }
  function save(records, build) {
    const items = records.map(({ finding: f, row }) => ({
      title: f.title, gene: f.gene, level: f.level_words, place: D.locus(row),
      placement: !row ? 'unplaced' : f.viewer ? 'reported locus' : 'gene span',
      variant: row?.hgvs, zygosity: row?.zyg, detail: f.detail,
      explanation: f.text, evidence: f.evidence, caveat: f.caveat, plan: f.plan, pipelineSteps: f.steps
    }));
    const file = new Blob([JSON.stringify({ build, findings: items }, null, 2)], { type: 'application/json' });
    const url = URL.createObjectURL(file);
    const a = el('a', { href: url, download: 'visible-findings.json' });
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  window.PGPExplorer = function (model, visible, report, navigate, onClose, loadGenes) {
    const byId = new Map(visible.map(r => [r.id, r]));
    const records = report.findings.map(f => ({ finding: f, row: byId.get(f.id) }));
    const build = model.doc.build;
    const dialog = el('dialog', { 'class': 'gx', 'aria-labelledby': 'gx-title' });
    const title = el('h2', { id: 'gx-title' }, 'Genome explorer');
    const close = button('close', 'Close  ×', () => dialog.close());
    const header = add(node('div', 'header'), title, node('span', 'build', build), close);
    const layout = node('div', 'layout'), left = node('div', 'overview');
    const plotBox = node('div', 'plot'), chroms = node('div', 'chromosomes');
    const summary = node('span', 'summary', 'Choose a chromosome to zoom in');
    const caption = add(node('div', 'caption'), node('span', 'key', '●  Mapped findings'), summary);
    const lane = node('div', 'lane');
    const stage = add(node('div', 'stage'), plotBox, chroms);
    add(lane, stage);
    const detail = node('section', 'detail');
    detail.setAttribute('aria-label', 'Selected finding');
    const search = el('input', { type: 'search', autocomplete: 'off', spellcheck: 'false',
      placeholder: 'Gene, rsID, HGVS or keyword', 'aria-label': 'Search visible report findings' });
    const filter = el('select', { 'aria-label': 'Filter by report level' });
    add(filter, el('option', { value: '' }, 'All report levels'));
    const levels = new Map(records.map(({ finding: f }) => [f.level, f.level_words || U.LEVEL_WORDS[f.level]]));
    levels.forEach((words, level) => add(filter, el('option', { value: level }, words)));
    const count = el('span', { role: 'status' });
    const rows = node('div', 'rows');
    const exportButton = button('save', 'Export JSON', () => save(filtered, build));
    exportButton.title = 'Download these findings and caveats to a private location';
    const tours = node('nav', 'tours');
    const guide = window.PGPExplorerTours.guide(tours,dialog,records,report,level => {
      search.value = '';
      filter.value = level;
      update();
      if (window.matchMedia('(max-width: 900px)').matches) detail.scrollIntoView({ block: 'start' });
    });
    add(left, tours, guide.lesson, caption, lane, node('p', 'hint', 'Lengths share one scale. Purple marks centromeres. Choose a dot to see its evidence.'),
      add(node('div', 'tools'), search, filter), add(node('div', 'count'), count, exportButton), rows);
    add(layout, left, detail);
    const controller=new AbortController();
    let retry;
    const snapshot=document.documentElement.dataset.pgpSnapshot;
    const projection=U.snapshot()?.projection_hash;
    const eligible=records.filter(({row,finding})=>row?.pos && finding.viewer && finding.gene &&
      row.id===finding.id && /^variant-([0-9]+|x|y)-[0-9]+-[acgt]-[acgt]$/.test(row.id));
    if(document.documentElement.dataset.mode!=='replay' && build==='GRCh38' &&
       /^[0-9a-f]{64}$/.test(snapshot) && /^[0-9a-f]{64}$/.test(projection) && eligible.length){
      const state=el('span',{role:'status'});
      const polling='Reading local VEP annotations. You can continue exploring.';
      let action=()=>scan(3000);
      const check=button('mane','Check protein changes',()=>action?.());
      const tools=add(node('div','mane-tools'),check,state);
      left.insertBefore(tools,rows);
      async function scan(delay){
        if(disposed || document.documentElement.dataset.pgpSnapshot!==snapshot)return;
        action=null;
        check.setAttribute('aria-disabled','true');
        if(state.textContent!==polling)state.textContent='Checking visible substitutions against local VEP and MANE Select…';
        try{
          const response=await fetch('map-missense',{method:'POST',cache:'no-store',mode:'same-origin',
            redirect:'error',signal:controller.signal,body:[projection,...eligible.map(x=>x.row.id)].join('\n')});
          if(response.status===409){
            state.textContent='Wait for the run to finish. If it has finished, reload the report and try again.';
            check.removeAttribute('aria-disabled');
            action=()=>scan(3000);
            return;
          }
          if(!response.ok)throw Error();
          const data=await response.json();
          if(disposed || document.documentElement.dataset.pgpSnapshot!==snapshot)return;
          if(data.state==='preparing'){
            state.textContent=polling;
            retry=setTimeout(()=>scan(Math.min(delay*2,60000)),delay);
            return;
          }
          if(data.state!=='ready')throw Error();
          const matches=[];
          for(const record of eligible){
            const mane=data.changes[record.row.id];
            if(!mane || !window.PGPProtein.substitution({...record,mane},build))continue;
            record.mane=mane;
            matches.push(record);
          }
          state.textContent=matches.length?matches.length+' verified MANE Select matches.':'No matching MANE Select missense models for these findings.';
          if(data.rebuild)state.textContent+=' Rebuild the local proteome with versioned Ensembl transcript headers.';
          if(matches.length){
            let current=0;
            check.textContent='Show matched finding';
            check.removeAttribute('aria-disabled');
            action=()=>{
              const record=matches[current++%matches.length];
              search.value=filter.value='';
              update();
              pick(filtered.indexOf(record));
              rows.children[selected].scrollIntoView({block:'nearest'});
              detail.querySelector('.gx-fly')?.focus();
            };
            if(filtered[selected]?.mane){
              if(layout.hidden)pendingRefresh=true;
              else if(!detail.contains(document.activeElement))pick(selected);
            }
          }
        }catch{
          if(disposed)return;
          state.textContent='Local VEP annotations unavailable.';
          check.removeAttribute('aria-disabled');
          action=()=>scan(3000);
        }
      }
    }
    add(dialog, header, layout);
    const structure = window.PGPStructure(dialog, layout, build);
    header.insertBefore(structure.launch, close);
    const flight = window.PGPFlight(dialog, layout, model, records, loadGenes, structure.launch);
    header.insertBefore(flight.launch, structure.launch);
    document.body.appendChild(dialog);
    dialog.showModal();
    const plot = window.PGPExplorerPlot(plotBox, model);
    let filtered = [], selected = -1, disposed = false, pendingRefresh = false;
    function dispose() {
      if (disposed) return;
      disposed = true;
      controller.abort();
      clearTimeout(retry);
      flight.dispose();
      structure.dispose();
      plot.dispose();
      dialog.remove();
      onClose();
    }
    function refreshOnShow() {
      if (pendingRefresh && !layout.hidden) {
        pendingRefresh = false;
        if (filtered[selected]?.mane) pick(selected);
      }
    }
    structure.onVisibility(visible => {
      flight.launch.hidden = visible;
      if (!visible) refreshOnShow();
    });
    flight.onVisibility(visible => {
      if (!visible) refreshOnShow();
    });
    dialog.addEventListener('close', dispose, { once: true });
    // Keep the underlying map's global shortcuts out of a modal.
    dialog.addEventListener('keydown', event => event.stopPropagation());
    function go(target) {
      dialog.close();
      navigate(target);
    }
    model.chroms.forEach((c, index) => {
      const b = button('chrom', c.n.replace(/^chr/, ''), event => {
        const hit = event.detail > 0 && plot.hit(c.n, event.clientY);
        if (!hit) { go({ index }); return; }
        pick(filtered.findIndex(record => record.row === hit));
        rows.children[selected].scrollIntoView({ block: 'nearest' });
      });
      const label = c.n + ' · ' + (c.len / 1e6).toFixed(1) + ' Mb';
      b.setAttribute('aria-label', 'Open ' + label);
      function highlight(active) {
        summary.textContent = active ? label : 'Choose a chromosome to zoom in';
        plot.highlight(active ? index : -1);
      }
      for (const event of ['pointerenter', 'focus']) b.addEventListener(event, () => highlight(true));
      for (const event of ['pointerleave', 'blur']) b.addEventListener(event, () => highlight(false));
      add(chroms, b);
    });
    function pick(i) {
      pendingRefresh = false;
      const record = filtered[i];
      flight.select(record);
      if (selected >= 0) rows.children[selected]?.setAttribute('aria-pressed', 'false');
      selected = record ? i : -1;
      detail.replaceChildren();
      detail.scrollTop = 0;
      plot.update(filtered.map(r => r.row).filter(Boolean), record?.row);
      if (!record) {
        add(detail, node('p', 'hint', 'No visible findings match. The map still opens each chromosome.'));
        return;
      }
      rows.children[i].setAttribute('aria-pressed', 'true');
      const { finding: f, row } = record;
      const next = button('step', 'Next →', () => move(1));
      const prev = button('step', '← Previous', () => move(-1));
      next.disabled = prev.disabled = filtered.length < 2;
      const counter = node('span', 'counter', (i+1) + ' / ' + filtered.length);
      counter.id = 'gx-counter';
      const heading = node('h3', 'title', f.title);
      heading.id = 'gx-finding';
      for (const step of [prev, next]) step.setAttribute('aria-describedby', 'gx-counter gx-finding');
      add(detail, add(node('div', 'pager'), prev, counter, next),
        U.findingLevel(f.level, f.level_words), heading,
        node('p', 'lead', f.text));
      const facts = [['Gene', f.gene], [row && !f.viewer ? 'Gene span' : 'Location', D.locus(row)], ['Variant', row?.hgvs],
        ['Zygosity', ({het: 'Heterozygous', hom: 'Homozygous', hemi: 'Hemizygous'})[row?.zyg]], ['Detail', f.detail]].filter(pair => pair[1]);
      add(detail, U.facts(facts));
      if (row) add(detail, button('zoom', 'Inspect on map  →', () => go({ id: row.id })));
      if (row) add(detail, button('fly', 'Explore in 3D', flight.open));
      if(record.mane){
        const m=record.mane;
        add(detail,U.facts([['VEP · MANE Select',m.coding],['Protein',m.hgvs],['Codons',m.codons]]));
      }
      structure.offer(record, detail);
      add(detail, node('h4', 'sub', 'Evidence'), U.facts(f.evidence),
        el('a', { href: 'finding/' + encodeURIComponent(f.id) + '/' }, 'Open finding and sources ↗'));
      window.PGPExplorerTours.evidence(detail,f,report.cpic);
      for (const text of f.caveat || []) add(detail, node('p', 'warning', text));
      if (f.plan?.length) {
        add(detail, node('h4', 'sub', 'Discussion plan'));
        const steps = el('ol');
        f.plan.forEach(text => add(steps, el('li', {}, text)));
        add(detail, steps);
      }
      add(detail, node('p', 'hint', 'Research result. Confirm any finding with a certified laboratory before acting on it.'));
    }
    function move(delta) {
      pick((selected + delta + filtered.length) % filtered.length);
      rows.children[selected].scrollIntoView({ block: 'nearest' });
      detail.querySelector(delta > 0 ? '.gx-step:last-child' : '.gx-step').focus({ preventScroll: true });
    }
    function update() {
      guide.update(filter.value);
      filtered = records.filter(r => (!filter.value || r.finding.level === filter.value) && D.matches(r, search.value));
      count.textContent = filtered.length + ' of ' + records.length + ' visible findings';
      exportButton.disabled = !filtered.length;
      rows.replaceChildren();
      filtered.forEach(({ finding: f, row }, i) => {
        const b = button('row', '', () => {
          pick(i);
          if (window.matchMedia('(max-width: 900px)').matches) detail.scrollIntoView({ block: 'start' });
        });
        b.setAttribute('aria-pressed', 'false');
        add(b, node('span', 'gene', f.gene || '—'), node('span', 'name', f.title),
          node('span', 'pos', row ? (f.viewer ? '' : 'Gene span · ') + D.locus(row) : 'Unplaced'));
        add(rows, b);
      });
      pick(0);
    }
    search.addEventListener('input', update);
    filter.addEventListener('change', update);
    update();
    return function () { dialog.close(); dispose(); };
  };
}());
