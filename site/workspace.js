/* Views share one source/visit selection. The hash also works under a Pages project path. */
(() => {
  const views = [...document.querySelectorAll('[data-view]')];
  const links = [...document.querySelectorAll('.views a')];
  const dashboard = document.getElementById('dashboard');
  const homeTitle = document.title;
  const state = RL.state;
  state.visit = 1;
  let view = 'overview';

  function showSections() {
    for (const section of views) section.hidden = section.dataset.view !== view;
    for (const el of document.querySelectorAll('[data-source-only]')) {
      el.hidden = Number(el.dataset.sourceOnly) !== state.src || view !== 'field';
    }
  }

  function linkSections() {
    const fieldLink = links.find(link => link.hash.split('?')[0] === '#field');
    fieldLink.hash = 'field?source=' + state.src + '&visit=' + state.visit;
    for (const link of document.querySelectorAll('#field .section-links a')) {
      const section = link.hash.split('?')[0];
      link.hash = section + '?source=' + state.src + '&visit=' + state.visit;
    }
  }

  function saveSelection() {
    linkSections();
    const destination = '#field?source=' + state.src + '&visit=' + state.visit;
    history.replaceState(null, '', destination);
  }

  function selectVisit(index) {
    state.visit = index;
    saveSelection();
    ['lc', 'visit-select', 'visit-detail', 'selected-stamp'].forEach(name => dash.draw(name));
  }

  RL.selectSource = id => {
    state.src = id;
    showSections();
    saveSelection();
    dash.refresh();
  };

  function route(focus) {
    const [anchor, query] = location.hash.slice(1).split('?');
    if (anchor === 'main-content') return;
    const target = document.getElementById(anchor);
    const requestedView = target?.closest('[data-view]')?.dataset.view;
    view = requestedView || 'overview';
    if (view === 'field') {
      const params = new URLSearchParams(query);
      // A plain link to the field always opens the baseline follow-up source.
      state.src = Number(params.get('source')) || 1272;
      state.visit = Number(params.get('visit')) || 1;
    }
    showSections();
    linkSections();
    for (const link of links) {
      if (link.hash.split('?')[0] === '#' + view) link.setAttribute('aria-current', 'page');
      else link.removeAttribute('aria-current');
    }
    const active = links.find(link => link.hasAttribute('aria-current'));
    document.title = requestedView ? active.textContent + ' · Roman photometry' : homeTitle;
    dash.refresh();
    if (target) {
      const destination = requestedView && anchor === view ? dashboard : target;
      if (focus && destination === dashboard && !dashboard.contains(document.activeElement)) {
        dashboard.focus({ preventScroll: true });
      }
      destination.scrollIntoView();
    } else if (focus) {
      window.scrollTo(0, 0);
    }
  }

  for (const [name, key] of Object.entries({
    'measured-count': 'measured', 'screened-count': 'screened',
    'visit-count': 'visits', 'review-count': 'blend_review',
  })) {
    dash.draw(name, el => {
      const st = dash.data('field_summary');
      if (st.status !== 'ok') return RL.placeholder(el, st);
      el.classList.remove('dash-skeleton');
      el.textContent = RL.fmt.int(st.data[0][key]);
    });
  }

  dash.calc('source-visits', {
    inputs: ['visits', 'lightcurves'],
    fn(visits, fits) {
      const bySource = d3.group(fits, row => row.source_id);
      return { visits, bySource };
    },
  });

  function selectedSeries(data) {
    const fits = new Map((data.bySource.get(state.src) || []).map(row => [row.index, row]));
    return data.visits.map(visit => ({ ...visit, fit: fits.get(visit.index) }));
  }

  dash.draw('visit-select', select => {
    const st = dash.data('visits');
    if (st.status !== 'ok') { select.disabled = true; return; }
    select.disabled = false;
    if (!st.data.some(row => row.index === state.visit)) {
      state.visit = st.data[0].index;
      saveSelection();
    }
    select.replaceChildren(...st.data.map(row =>
      new Option('Visit ' + row.index + ' · ' + RL.fmt.dt(new Date(row.utc)) + ' UTC', row.index)));
    select.value = state.visit;
    select.onchange = () => selectVisit(Number(select.value));
  });

  dash.draw('visit-detail', el => {
    const st = dash.data('source-visits');
    if (st.status !== 'ok') return RL.placeholder(el, st);
    el.classList.remove('dash-skeleton');
    const row = selectedSeries(st.data).find(v => v.index === state.visit);
    if (!row?.fit) { el.textContent = 'No finite fit archived for this visit.'; return; }
    const { fit } = row;
    const error = Number.isFinite(row.flux_to_scaled) ? ' ± ' + RL.fmt.f2(fit.flux_err * row.flux_to_scaled) : '';
    el.textContent = 'Scaled flux ' + RL.fmt.f2(fit.scaled_flux) + error +
      ' · Reduced χ² ' + RL.fmt.f2(fit.reduced_chi2) + ' · ' + (fit.usable ? 'Usable' : 'Flagged');
  });

  dash.draw('lc', el => {
    const st = dash.data('source-visits');
    if (st.status !== 'ok') return RL.placeholder(el, st);
    el.classList.remove('dash-skeleton');
    el.replaceChildren();
    const series = selectedSeries(st.data);
    const points = series.filter(row => row.fit);
    if (!points.length) { el.textContent = 'No finite measurements for this source.'; return; }
    const width = el.clientWidth, height = 230;
    const svg = d3.select(el).append('svg').attr('viewBox', [0, 0, width, height]).attr('height', height);
    const sigma = row => row.fit.flux_err * (row.flux_to_scaled ?? 0);
    const y = d3.scaleLinear()
      .domain([d3.min(points, row => row.fit.scaled_flux - sigma(row)), d3.max(points, row => row.fit.scaled_flux + sigma(row))])
      .nice(5).range([height - 27, 27]);
    const left = RL.measure(svg, y.ticks(5).map(String)) + 12;
    const gap = width < 480 ? 18 : 36;
    const span = (width - left - gap - 14) / 2;
    svg.append('g').attr('class', 'grid').attr('transform', 'translate(' + left + ',0)')
      .call(d3.axisLeft(y).ticks(5).tickSize(-(width-left-12)).tickFormat(''));
    svg.append('g').attr('class', 'axis').attr('transform', 'translate(' + left + ',0)').call(d3.axisLeft(y).ticks(5));
    const tip = RL.tip(el);
    for (const [block, visits] of d3.group(series, row => row.block)) {
      const start = Date.parse(visits[0].utc);
      const hour = row => (Date.parse(row.utc) - start) / 3600000;
      const offset = left + (block === 2 ? span + gap : 0);
      const x = d3.scaleLinear().domain([0, d3.max(visits, hour)]).range([offset + 5, offset + span - 2]);
      const fits = visits.filter(row => row.fit);
      const color = RL.col(block - 1);
      svg.append('text').attr('x', offset + span / 2).attr('y', 14).attr('text-anchor', 'middle').text('Block ' + block);
      svg.append('g').attr('class', 'axis').attr('transform', 'translate(0,' + (height-27) + ')')
        .call(d3.axisBottom(x).ticks(Math.max(2, Math.floor(span / 64))).tickFormat(value => value + 'h'));
      svg.append('g').selectAll('line').data(fits).join('line')
        .attr('x1', r => x(hour(r))).attr('x2', r => x(hour(r)))
        .attr('y1', r => y(r.fit.scaled_flux - sigma(r))).attr('y2', r => y(r.fit.scaled_flux + sigma(r))).attr('stroke', color);
      const selected = fits.find(r => r.index === state.visit);
      if (selected) svg.append('circle').attr('cx', x(hour(selected))).attr('cy', y(selected.fit.scaled_flux))
        .attr('r', 8).attr('fill', 'none').attr('stroke', 'var(--color-fg)');
      svg.append('g').selectAll('circle').data(fits).join('circle')
        .attr('cx', r => x(hour(r))).attr('cy', r => y(r.fit.scaled_flux)).attr('r', 4)
        .attr('stroke', color).attr('fill', r => r.fit.usable ? color : 'var(--color-panel)').style('cursor', 'pointer')
        .on('click', (_, r) => selectVisit(r.index))
        .on('pointermove', (event, r) => tip.show(event, ['Visit ' + r.index, ['Scaled flux', RL.fmt.f2(r.fit.scaled_flux)], ['Quality', r.fit.usable ? 'Usable' : 'Flagged']]))
        .on('pointerleave', () => tip.hide());
    }
  });

  document.querySelector('.skip').addEventListener('click', event => {
    event.preventDefault();
    document.getElementById('main-content').focus();
  });
  window.addEventListener('hashchange', () => route(true));
  route(false);
})();
