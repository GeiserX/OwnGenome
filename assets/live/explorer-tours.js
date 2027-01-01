// The caller passes the same visible results as the evidence pane. Never
// reconstruct a missing finding from the map, or a drug list from a gene name.
(function () {
  'use strict';
  const paths = [
    ['act', 'Discuss first', 'Start with the findings the report suggests taking to a doctor. Check what needs confirmation and bring the discussion plan.'],
    ['medicine', 'Medicines', 'Review each result with your prescriber or pharmacist. Keep taking medicines as prescribed until you speak with them.'],
    ['carrier', 'Carrier status', 'Read each inheritance note. A carrier finding on its own cannot tell you whether a child will be affected.'],
    ['review', 'Worth a look', 'These findings have questions attached. Start with the explanation, then look at the evidence and its limits.'],
    ['ancestry-fine', 'Ancestry'],
    ['traits-panel', 'Traits']
  ];
  function routes(records, sections) {
    return paths.filter(([id,,lesson]) => lesson
      ? records.some(r => r.finding.level === id) : sections.includes(id))
      .map(([id,label,lesson]) => ({id,label,lesson}));
  }
  function medicines(f, card) {
    if (!card || card.id !== 'cpic' || f.card !== card.id || f.level !== 'medicine' ||
        !f.gene || f.gene.startsWith('HLA-') || card.lines?.length) return [];
    const status = (f.evidence || []).filter(([label]) => label === 'Status');
    if (status.length !== 1 || status[0][1] !== 'non-normal') return [];
    const names = card.drug_reference?.[f.gene];
    return Array.isArray(names) ? names : [];
  }

  if (typeof module !== 'undefined') {
    module.exports = { routes, medicines };
    return;
  }
  const { add, el, table } = window.PGPUI;
  function guide(host, dialog, records, report, choose) {
    host.setAttribute('aria-label', 'Guided review');
    host.classList.add('gx-guide');
    const buttons = new Map();
    const lesson = el('p', { 'class':'gx-lesson', role:'status' });
    function step(id,label) {
      const button = el('button',{type:'button'},label);
      button.addEventListener('click', () => choose(id));
      add(host,button);
      buttons.set(id,button);
    }
    const available = routes(records,report.sections);
    if (available.some(r => r.lesson)) step('', 'All findings');
    for (const r of available) {
      if (r.lesson) step(r.id,r.label);
      else {
        const link = el('a',{href:'#s/'+r.id},r.label+' ↗');
        link.addEventListener('click', () => dialog.close());
        add(host,link);
      }
    }
    function update(level) {
      for (const [id,button] of buttons) button.setAttribute('aria-pressed',String(level === id));
      lesson.textContent = available.find(r=>r.id === level)?.lesson || '';
    }
    return { lesson, update };
  }
  function evidence(host,f,card) {
    if (!card || f.card !== 'cpic' || f.level !== 'medicine') return;
    for (const line of card.lines || []) add(host,el('p',{'class':'gx-warning'},line));
    const names = medicines(f,card);
    const block = el('section',{'class':'gx-prescriber'});
    if (names.length) {
      const list = el('details',{'class':'gx-drugs'});
      add(list, el('summary',{},'Gene–drug reference · '+names.length+' medicines'),
        el('p',{},'Examples from step 27’s general gene–drug table. Your PharmCAT report may list different medicines. This table does not show what you take or which recommendations apply to you.'),
        table({columns:['Medicine','Gene'],rows:names.map(name=>[name,f.gene])},names.length));
      add(block,list);
    }
    add(block,el('p',{},'Ask your prescriber to check the full step 27 report, including other medicines and any warnings, before applying a result.'),
      el('a',{href:'#s/cpic'},'Open CPIC report section ↗'));
    block.querySelector('a').addEventListener('click',()=>host.closest('dialog').close());
    add(host,block);
  }
  window.PGPExplorerTours = { guide, evidence };
}());
