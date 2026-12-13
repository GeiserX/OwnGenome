// Reference-only inspector. Never infer a transcript from the gene symbol,
// or attach a manually entered substitution to a person's report.
(function () {
  'use strict';
  const { add, el } = window.PGPUI;
  const { parse, inspect } = window.PGPProtein;

  function button(label, action, name) {
    const b = el('button', { type: 'button', 'class': name }, label);
    b.addEventListener('click', action);
    return b;
  }

  window.PGPStructure = function (dialog, layout) {
    const replay = document.documentElement.dataset.mode === 'replay';
    const section = el('section', { 'class': 'gx-structure', hidden: true, 'aria-label': 'Protein structure' });
    const launch = button('Protein 3D', () => show(''), 'gx-protein');
    const bar = el('div', { 'class': 'gx-tools' });
    const input = el('input', { type:'text', spellcheck:'false', autocomplete:'off', maxlength:64,
      'aria-label':'Versioned Ensembl protein substitution', placeholder:'ENSP…:p.Ala42Gly' });
    const status = el('p', { role:'status' });
    const outlet = el('div', { 'class': 'gx-model' });
    const back = button('← Findings', hide, 'gx-back');
    const run = button('Show structure', load);
    const intro = el('p', {}, 'Enter a versioned HGVSp missense change from VEP. A manual entry examines a reference model and does not change your report.');
    if (replay) {
      input.hidden = run.hidden = true;
      intro.textContent = 'Public example · NUDT4B. Residue 90 is marked for navigation. It is unrelated to the demo findings.';
    }
    add(section, add(bar,back,input,run), intro, status, outlet);
    add(dialog, section);
    let orbit, controller, source, opener;

    function clear() {
      controller?.abort();
      orbit?.dispose();
      controller = orbit = null;
      outlet.replaceChildren();
      status.textContent = '';
    }
    let visibility;
    function show(value) {
      visibility?.(true);
      opener = document.activeElement;
      layout.hidden = true;
      launch.hidden = true;
      section.hidden = false;
      input.value = source = value;
      (replay ? back : input).focus();
      if (replay || value) load();
    }
    function hide() {
      visibility?.(false);
      clear();
      section.hidden = true;
      layout.hidden = launch.hidden = false;
      input.value = source = '';
      if (opener?.isConnected) opener.focus();
      else launch.focus();
    }
    input.addEventListener('input', clear);
    input.addEventListener('keydown', e => {
      if (e.key === 'Enter') { e.preventDefault(); load(); }
    });
    async function load() {
      clear();
      const change = replay ? {protein:'NUDT4B', at:89, from:'R'} : parse(input.value);
      if (!change) {
        status.textContent = 'Use a versioned ENSP identifier and one substitution, such as ENSP00000000001.2:p.Ala10Gly.';
        return;
      }
      status.textContent = 'Looking in the local reference cache…';
      controller = new AbortController();
      const { signal } = controller;
      try {
        const options = {mode:'same-origin', credentials:'same-origin', redirect:'error', cache:'no-store', signal};
        const response = replay
          ? await fetch('../../assets/demo-protein.json', options)
          : await fetch('/map/protein', {...options, method:'POST', body:change.protein});
        if (signal.aborted) return;
        if (!response.ok) {
          status.textContent = replay ? 'The public example is unavailable.' : 'No local trace for this protein version. The live server needs a reference cache prepared with og map proteome.';
          return;
        }
        const ref = await response.json();
        if (signal.aborted) return;
        const match = inspect(ref, change);
        if (!match) {
          status.textContent = 'No verified mapping. Check the protein version, position and reference amino acid.';
          return;
        }
        const origin = source && source === input.value ? 'Selected finding' : 'Manual reference lookup';
        status.textContent = (replay ? 'Public example' : origin) +
          ' · ' + ref.protein + ' · ' + ref.accession + ' · ' + ref.sequence.length + ' residues';
        display(ref,change,match);
      } catch {
        if (!signal.aborted) status.textContent = 'The local reference could not be read. Try again when the live site is available.';
      }
    }
    function display(ref, change, match) {
      const pane = el('div', { 'class':'gx-model-view' });
      const place = change.from + (change.at+1);
      const canvas = el('canvas', {tabindex:'0', role:'application'});
      const controls = el('div', { 'class':'gx-orbit' });
      const view = el('span', {role:'status', 'class':'gx-projection'});
      add(pane,canvas,view,controls);
      const info = el('div', { 'class':'gx-model-notes' });
      add(outlet,pane,info);
      function fallback() {
        orbit?.dispose();
        orbit = null;
        const inside = pane.contains(document.activeElement);
        const message = el('p', {tabindex:'-1', role:'status'}, '3D requires WebGL2. The local confidence and spatial distances are listed here.');
        pane.replaceChildren(message);
        if (inside) message.focus();
      }
      orbit = window.PGPOrbit(canvas,ref,change.at,fallback, focused => {
        view.textContent = focused ? 'Cutaway · foreground clipped 2 Å in front of the site' : 'Whole chain';
        canvas.setAttribute('aria-label', ref.protein + ', ' + place + ' marked. ' + view.textContent +
          '. Drag or use arrow keys to rotate. Plus and minus zoom. End centres the site and Home resets.');
      });
      if (orbit) {
        for (const [key,label] of [['site','Focus site'],['all','Whole chain'],['left','Rotate left'],
          ['right','Rotate right'],['up','Tilt up'],['down','Tilt down'],['in','Zoom in'],['out','Zoom out']]) {
          add(controls,button(label, () => orbit.act(key)));
        }
      } else fallback();
      const confidence = match.confidence;
      const neighbours = el('ol', { 'class':'gx-neighbours' });
      for (const n of match.neighbours) {
        add(neighbours,el('li',{},ref.sequence[n.at]+(n.at+1) + ' · ' + n.distance.toFixed(2) + ' Å · pLDDT ' + ref.points[n.at][3].toFixed(2)));
      }
      add(info, el('h3',{}, change.to ? place + ' → ' + change.to : 'Reference · ' + place),
        el('p', { 'class':'gx-confidence' }, 'Local confidence at ' + place + ' · pLDDT ' + confidence.toFixed(2) + ' / 100'),
        el('p',{}, 'Gold marks the reference residue. This model cannot predict the effect of a substitution.'),
        confidence < 70 || match.neighbours.some(n => ref.points[n.at][3] < 70) ? el('p',{ 'class':'gx-warning' },'Low confidence at this site or a nearby residue. The shape and distances around this site may be unreliable.') : null,
        el('p', { 'class':'gx-scale' }, 'pLDDT · blue ≥90 · teal 70–89 · sand 50–69 · violet <50'),
        el('h4',{}, 'C-alpha neighbours within 8 Å'),
        el('p',{}, 'Distances are between backbone atoms. Proximity alone does not establish a chemical contact or a functional site.'),
        match.neighbours.length ? neighbours : el('p',{},'None in this reference.'),
        el('p',{ 'class':'gx-hint' },'AlphaFold DB v6 · Google DeepMind and EMBL-EBI · CC BY 4.0 · C-alpha trace of the reference sequence.'));
    }
    function offer(record, host) {
      if (replay) return;
      const f = record.finding;
      const values = [record.row?.hgvs, f.detail].concat((f.evidence || []).map(x => x[1]));
      const options = new Map();
      for (const v of values) {
        if (typeof v !== 'string') continue;
        const parsed = parse(v);
        if (parsed) options.set(`${parsed.protein}:${parsed.from}${parsed.at}${parsed.to}`, v.trim());
      }
      if (options.size === 1) {
        add(host, button('Inspect reference protein', () => show([...options.values()][0])));
      }
    }
    return { launch, offer, dispose: clear, onVisibility(handler) { visibility = handler; } };
  };
}());
