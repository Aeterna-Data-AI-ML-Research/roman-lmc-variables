// Minimal stand-in for the dashboard runtime so the page runs as a plain static site.
// It loads the JSON files in data/, runs the page's calcs and redraws each drawing
// when data arrives or its element changes width.
(function () {
  const files = {};
  const calcs = {};
  const draws = {};
  const state = {};
  const cache = {};

  function load(id) {
    if (state[id]) return;
    state[id] = { status: 'loading', data: [] };
    fetch('data/' + id + '.json')
      .then((r) => { if (!r.ok) throw new Error(r.status + ' ' + r.statusText); return r.json(); })
      .then((j) => { state[id] = { status: 'ok', data: Array.isArray(j) ? j : j.rows || j }; changed(); })
      .catch((e) => { state[id] = { status: 'error', data: [], message: String(e) }; changed(); });
  }

  let pending = false;
  function changed() {
    for (const k in cache) delete cache[k];
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => { pending = false; redrawAll(); });
  }

  function data(id) {
    if (calcs[id]) {
      if (cache[id]) return cache[id];
      const c = calcs[id];
      const ins = c.inputs.map((i) => data(i));
      const bad = ins.find((s) => s.status !== 'ok');
      if (bad) return { status: bad.status, data: null };
      try { cache[id] = { status: 'ok', data: c.fn(...ins.map((s) => s.data)) }; }
      catch (e) { cache[id] = { status: 'error', data: null, message: String(e) }; }
      return cache[id];
    }
    load(id);
    return state[id];
  }

  function runOne(name, el) {
    const d = draws[name];
    if (!d || el.closest('[hidden]')) return;
    try {
      if (typeof d === 'function') d(el);
      else {
        if (!el.__made) { el.replaceChildren(); el.__made = { v: d.mount ? d.mount(el) : undefined }; }
        if (d.update) d.update(el, el.__made.v);
      }
    } catch (e) { console.error('draw ' + name, e); }
  }
  function redraw(name) {
    document.querySelectorAll('[data-draw="' + name + '"]').forEach((el) => runOne(name, el));
  }
  function redrawAll() { Object.keys(draws).forEach(redraw); }

  const widths = new WeakMap();
  const ro = new ResizeObserver((entries) => {
    entries.forEach((en) => {
      const el = en.target, w = Math.round(en.contentRect.width);
      if (widths.get(el) === w) return;
      const first = !widths.has(el);
      widths.set(el, w);
      if (!first) runOne(el.getAttribute('data-draw'), el);
    });
  });

  window.dash = {
    colors: ['var(--series-1)', 'var(--series-2)', 'var(--series-3)', 'var(--series-4)', 'var(--series-5)', 'var(--series-6)', 'var(--series-7)', 'var(--series-8)'],
    data,
    calc(id, o) { calcs[id] = o; },
    loader() {},
    onData(fn) { fn(); },
    draw(name, fn) {
      if (fn === undefined) { redraw(name); return; }
      draws[name] = fn;
    },
    params() { return {}; },
    setParams() {},
    resetParams() {},
    setLink() {},
    refresh: changed,
  };

  document.addEventListener('DOMContentLoaded', () => {
    redrawAll();
    document.querySelectorAll('[data-draw]').forEach((el) => ro.observe(el));
  });
})();
