// search.js: find a gene symbol or rsID across one run's results (a plugin, rust/crates/og-live/src/search.rs).
// When state.json says the run's <sample>_search_index.json exists, it is fetched once from the
// run folder (same origin, nothing else; again only when the report is written anew). Typing
// filters that index here in the browser: no request per keystroke, so the query is in no
// request and no server log. A hit lists each section that names the term, with a link to it in
// the report and, for a mention with a locus, to the reads in the genome viewer (in the demo, which
// has no reads, the words Reads: not in the demo instead). The query rule
// is og report index's query() (rust/crates/og-render/src/index.rs):
// an rsID, a gene symbol (a prefix also lists the terms that start with it, in sorted order), or
// a position, which the index cannot answer (scripts/owngenome-lookup.sh can).
// The box sits in the page header; on a person's page a hit opens its card (#s/<section>).
// rust/crates/og-render/tests/index_search.rs runs match() under node against the Rust rule.
(function (root) {
  'use strict';
  var SUGGESTIONS = 20;

  // Why the reports have no finding for a term: the lines og_lookup::why wrote into the index, or none for a term
  // with a finding, for the start of other terms' names (`namedOnly`: the index has no answer of its own for it, as
  // it has for F2 beside F2R) and for an index of an older version.
  function whyOf(index, kind, term, namedOnly) {
    var why = index && index.why;
    if (!why || !why.answers) { return []; }
    var names = why[kind + 's'] || {};
    var at = Object.prototype.hasOwnProperty.call(names, term) ? names[term] : namedOnly ? null : why[kind];
    return at === null ? [] : why.answers[at] || [];
  }

  // What the page says of it. A page that keeps results closed gives the one closed answer to every query, so
  // that no query tells whether a closed result exists.
  function whyLines(index, r, closed) {
    if (r.kind !== 'gene' && r.kind !== 'rsid') { return []; }
    if (closed) { return index && index.why && index.why.closed ? [index.why.closed] : []; }
    return r.why;
  }

  // The hits of a term that the page shows. `hidden` says which it keeps closed; without it, it shows all.
  function visibleItems(index, t, hidden) {
    var terms = (index && index.terms) || {};
    var items = Object.prototype.hasOwnProperty.call(terms, t) ? terms[t] || [] : [];
    return hidden ? items.filter(function (it) { return !hidden(it); }) : items;
  }

  // A closed hit is left out first, so that it takes no place in the list of suggestions.
  function match(index, q, hidden) {
    q = String(q || '').trim();
    var terms = (index && index.terms) || {};
    if (/^rs\d+$/i.test(q)) {
      var t = q.toLowerCase();
      return { kind: 'rsid', term: t, items: visibleItems(index, t, hidden), suggestions: [], why: whyOf(index, 'rsid', t) };
    }
    var site = /^(?:chr)?([0-9]{1,2}|X|Y|M|MT)[:_-]([0-9][0-9,]*)$/i.exec(q);
    if (site) {
      // Position 0 is no position (genome_lookup.parse_query refuses it too).
      var kind = parseInt(site[2].replace(/,/g, ''), 10) < 1 ? 'error' : 'site';
      return { kind: kind, term: null, items: [], suggestions: [], why: [] };
    }
    if (/^[A-Za-z0-9][A-Za-z0-9._-]*$/.test(q)) {
      var g = q.toUpperCase();
      var sugg = Object.keys(terms).sort().filter(function (k) { return k !== g && k.indexOf(g) === 0 && visibleItems(index, k, hidden).length; });
      var items = visibleItems(index, g, hidden);
      return { kind: 'gene', term: g, items: items, suggestions: sugg.slice(0, SUGGESTIONS),
        why: whyOf(index, 'gene', g, !items.length && sugg.length > 0) };
    }
    return { kind: 'error', term: null, items: [], suggestions: [], why: [] };
  }

  // How many terms have a hit the page shows. A count of every term would tell that a closed result exists.
  function visibleTerms(index, hidden) {
    var terms = (index && index.terms) || {};
    return Object.keys(terms).filter(function (t) { return visibleItems(index, t, hidden).length; }).length;
  }

  // The step states that leave no completed result in this run. The index can still hold an earlier
  // run's result for such a step (state stale), so these steps are not called unsearched.
  var NOT_DONE = ['failed', 'skipped', 'not finished', 'waiting', 'running'];

  // What a search with no hit says. No mention is no negative test: a section whose step did not complete in
  // this run holds at most an earlier run's result, and the reports do not list every variant. `steps` is
  // state.json's step list; the steps with no completed result in this run are named.
  function noHit(term, steps) {
    var out = ['None of the results this page holds mentions ' + term + '. That is not a negative test: a section '
      + 'whose step did not complete in this run holds at most what an earlier run wrote, and the reports do not '
      + 'list every variant (variants of uncertain significance, low-confidence calls). For a genotype, run '
      + 'scripts/owngenome-lookup.sh on this computer.'];
    var open = (Array.isArray(steps) ? steps : []).filter(function (s) {
      return s && NOT_DONE.indexOf(s.state) >= 0;
    }).map(function (s) { return (s.label || 'step ' + s.step) + ' (' + s.state + ')'; });
    if (open.length) {
      out.push('No completed result in this run: ' + open.join(', ') + '. A result an earlier run wrote for '
        + 'these steps stays searchable, marked as from an earlier run.');
    }
    return out;
  }

  if (typeof module !== 'undefined' && module.exports) { module.exports = { match: match, noHit: noHit, visibleTerms: visibleTerms, whyLines: whyLines }; }
  if (!root || !root.PGP || typeof document === 'undefined') { return; }

  var index = null, shownKey = null, request = null, input = null, out = null, status = null;
  var steps = [], stepsKey = '';

  function el(tag, attrs, text) {
    var e = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (text !== undefined && text !== null) { e.textContent = String(text); }
    return e;
  }

  function panel(box) {
    box.appendChild(el('h2', {}, 'Search the results'));
    var form = el('form', { role: 'search' });
    form.addEventListener('submit', function (e) { e.preventDefault(); show(); });
    input = el('input', { type: 'search', 'aria-label': 'Gene symbol or rsID', placeholder: 'Search arrives with the report',
                          autocomplete: 'off', spellcheck: 'false' });
    input.disabled = true;
    input.addEventListener('input', show);
    form.appendChild(input);
    box.appendChild(form);
    status = el('p', { 'class': 'muted search-status' }, 'The search opens when the report step has written its index.');
    box.appendChild(status);
    out = el('div', { 'class': 'search-results', 'aria-live': 'polite' });
    box.appendChild(out);
  }

  function item(it) {
    var li = el('li', { 'data-section': it.section });
    var head = el('p', {});
    var live = document.getElementById('results');
    var card = live ? '#s/' + (it.anchor || it.section) : 'report.html#' + (it.anchor || '');
    head.appendChild(root.PGPUI.reportLink({ href: card, 'class': 'report' }, it.title,
      !live && root.PGP.state.report_pending));
    head.appendChild(document.createTextNode(' (step ' + it.step + ')' + (it.state === 'stale' ? ', stale: from an earlier run' : it.state === 'older' ? ', in part from an earlier run' : '')
      + ': ' + it.count + (it.count === 1 ? ' mention' : ' mentions')));
    li.appendChild(head);
    var ul = el('ul', {});
    (it.mentions || []).forEach(function (m) {
      var x = el('li', {}, m.text);
      if (m.locus) {
        x.appendChild(document.createTextNode(' · '));
        // The demo (a replay) has no reads: say so here, not on the viewer page the link would open.
        x.appendChild(document.documentElement.getAttribute('data-mode') === 'replay'
          ? el('span', { 'class': 'viewer' }, 'Reads: not in the demo')
          : el('a', { href: 'viewer/#' + m.locus, 'class': 'viewer' }, 'reads at ' + m.locus));
      }
      ul.appendChild(x);
    });
    if (it.count > (it.mentions || []).length) {
      ul.appendChild(el('li', { 'class': 'muted' }, '... and ' + (it.count - it.mentions.length) + ' more in ' + it.source));
    }
    li.appendChild(ul);
    return li;
  }

  // A hit the page keeps closed (person.js's PGP.searchHidden: on a child's page, every hit until the results
  // have answered, and a hit tagged (it.veil) with a result to act on that is not open) is left out, and so is a
  // suggested term that only such hits name. A child's report with a result to act on still closed never reaches
  // the page (the report gate in core.js). A page that keeps results closed says so whether or not anything was
  // left out.
  function hidden(it) { return !!(root.PGP.searchHidden && root.PGP.searchHidden(it.section, it.anchor, it.veil || null)); }
  function closedNote() {
    return root.PGP.searchHidden && root.PGP.searchHidden(null, null)
      ? el('p', { 'class': 'muted search-closed' }, 'Results this page keeps closed are left out of the search until they are opened.')
      : null;
  }

  function countTerms() {
    if (!index) { return; }
    status.textContent = visibleTerms(index, hidden) + ' genes and rsIDs in these results. Typing searches them here, in this browser.';
  }
  // The index can arrive before the results. Until then the page can keep every hit closed, so count again when the
  // page has drawn them (person.js).
  document.addEventListener('pgp:cards', countTerms);

  function show() {
    if (!out) { return; }
    countTerms();
    out.textContent = '';
    var q = input.value;
    if (!index || !q.trim()) { document.documentElement.removeAttribute('data-pgp-search'); return; }
    var r = match(index, q, hidden);
    document.documentElement.setAttribute('data-pgp-search', String(r.items.length));
    if (r.kind === 'site') {
      out.appendChild(el('p', {}, 'The search finds gene symbols and rsIDs. A position is a question about the genotype: '
        + 'run scripts/owngenome-lookup.sh on this computer.'));
      return;
    }
    if (r.kind === 'error') {
      out.appendChild(el('p', {}, 'Type a gene symbol (CFTR) or an rsID (rs123).'));
      return;
    }
    if (r.items.length) {
      out.appendChild(el('h3', {}, r.term));
      var ul = el('ul', { 'class': 'search-hits' });
      r.items.forEach(function (it) { ul.appendChild(item(it)); });
      out.appendChild(ul);
    } else {
      noHit(r.term, steps).forEach(function (t) { out.appendChild(el('p', {}, t)); });
    }
    var why = whyLines(index, r, !!(root.PGP.searchHidden && root.PGP.searchHidden(null, null)));
    if (why.length) {
      out.appendChild(el('h3', {}, 'Why nothing more is reported'));
      why.forEach(function (t) { out.appendChild(el('p', { 'class': 'search-why' }, t)); });
    }
    if (r.suggestions.length) {
      var p = el('p', { 'class': 'suggestions' }, 'Starting with ' + r.term + ': ');
      r.suggestions.forEach(function (t, i) {
        if (i) { p.appendChild(document.createTextNode(', ')); }
        var b = el('button', { type: 'button' }, t);
        b.addEventListener('click', function () {
          input.value = t;
          // Keep :focus-within on the search slot when show() removes this button.
          input.focus();
          show();
        });
        p.appendChild(b);
      });
      out.appendChild(p);
    }
    var note = closedNote();
    if (note) { out.appendChild(note); }
  }

  function clear() {
    shownKey = null;
    request = null;
    index = null;
    input.disabled = true;
    input.placeholder = 'Search arrives with the report';
    status.textContent = 'The search opens when the report step has written its index.';
    show();
  }

  function useIndex(data) {
    if (!data || !data.terms) { return; }
    index = data;
    input.disabled = false;
    input.placeholder = 'Gene or rsID, like BRCA2';
    show();
  }

  var reportPending, filtered = false;
  function onState(state) {
    var c = state && state.plugins && state.plugins.search;
    if (!out) { return; }
    var nextFiltered = root.PGPUI.filteredResults(state);
    if (nextFiltered !== filtered) { clear(); }
    filtered = nextFiltered;
    // A step that fails or ends changes what a search with no hit names as having no completed result in this run.
    steps = state && Array.isArray(state.steps) ? state.steps : [];
    var nextStepsKey = JSON.stringify(noHit('', steps).slice(1));
    if (nextStepsKey !== stepsKey) {
      stepsKey = nextStepsKey;
      if (index) { show(); }
    }
    if (reportPending !== state.report_pending) {
      reportPending = state.report_pending;
      if (index) { show(); }
    }
    // What the page keeps closed can change with the state.
    countTerms();
    if (c && 'data' in c) {
      if (!c.data) {
        if (request || index) { clear(); }
        return;
      }
      shownKey = null;
      request = null;
      useIndex(c.data);
      return;
    }
    if (!c || !c.file) {
      if (request || index) { clear(); }
      return;
    }
    var key = c.file + '@' + (c.mtime || '');
    if (key === shownKey) { return; }
    shownKey = key;
    var mine = request = {};
    fetch(encodeURIComponent(c.file), { credentials: 'same-origin', cache: 'no-store' })
      // A refused or missing file (an expired session, a file mid-rewrite) clears the key, so the next state retries.
      .then(function (r) {
        if (mine !== request) { return null; }
        if (!r.ok) { shownKey = null; return null; }
        return r.json();
      })
      .then(function (data) {
        if (mine === request) { useIndex(data); }
      })
      .catch(function () { if (mine === request) { shownKey = null; } });
  }

  // family.html loads the plugins without live.js: nothing to register there.
  if (root && root.PGP) { root.PGP.register({ name: 'search', slot: 'search-slot', panel: panel, onState: onState }); }
}(typeof window !== 'undefined' ? window : null));
