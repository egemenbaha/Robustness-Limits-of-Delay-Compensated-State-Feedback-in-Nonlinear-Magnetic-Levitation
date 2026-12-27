'use strict';

// The Monte Carlo table has its own controls. It never mutates the nominal release.
(function study(data) {
  if (!data) return;
  const byId = id => document.getElementById(id);
  const matrix = byId('study-matrix');
  const menu = byId('study-axis');
  const tuning = byId('study-tuning');
  const buttons = document.querySelectorAll('[data-ceiling]');
  const names = {delay: 'Delay', R: 'Resistance', L0: 'Inductance', mass: 'Mass'};
  const axisUnits = {delay: 'Delay (ms)', R: 'R (% nominal)', L0: 'L₀ (% nominal)', mass: 'm (% nominal)'};
  const format = new Intl.NumberFormat('en-US');
  const percent = (count, n) => n ? 100 * count / n : 0;
  let ceiling = 'all';
  let selectedBin = 0;

  // Keep the legend fixed across voltage ceilings and grouped parameters.
  // The two tuning rules span very different ranges of settling rates.
  function scaleLimit(groups) {
    let maximum = 10;
    for (const group of Object.values(groups)) {
      for (const key of Object.keys(names)) {
        for (const bin of group[key]) {
          maximum = Math.max(maximum, 10 * Math.ceil(percent(Math.max(...bin.settled), bin.n) / 10));
        }
      }
    }
    return maximum;
  }
  byId('study-size').textContent = format.format(data.n);

  function element(tag, text) {
    const node = document.createElement(tag);
    node.textContent = text;
    return node;
  }

  function share(count, n) {
    if (!n) return '—';
    const rate = percent(count, n);
    if (count && rate < 0.1) return '<0.1';
    if (count < n && rate > 99.9) return '>99.9';
    return rate.toFixed(1);
  }

  function render() {
    const groups = tuning.value === 'secondary' ? data.secondary.groups : data.groups;
    const group = groups[ceiling];
    const maximum = scaleLimit(groups);
    byId('study-maximum').textContent = maximum + '%';
    const axis = menu.value;
    const bins = [group.summary, ...group[axis]];
    const tick = i => i === 0 ? 'All' : (axis === 'delay' ? String(i - 1) : (86 + 4*i) + '–' + (90 + 4*i));
    const label = i => i === 0 ? 'All groups' :
      (axis === 'delay' ? tick(i) + ' ms delay' : names[axis] + ' ' + tick(i) + '%');
    const columns = [];
    let selected = -1;

    function select(i) {
      if (selected === i) return;
      selected = i;
      selectedBin = i;
      columns.forEach((column, j) => {
        column.setAttribute('aria-pressed', String(i === j));
        column.tabIndex = i === j ? 0 : -1;
      });
      const bin = bins[i];
      byId('study-selection').textContent = label(i) + ' · ' + format.format(bin.n) + ' trials';
      byId('study-counts').replaceChildren(...data.names.map((name, j) => {
        const row = document.createElement('tr');
        const th = element('th', name);
        th.scope = 'row';
        const rate = percent(bin.settled[j], bin.n);
        const precision = rate > 0 && rate < 0.1 ? 3 : 2;
        row.append(th, element('td', format.format(bin.settled[j])),
          element('td', bin.n ? rate.toFixed(precision) + '%' : '—'),
          element('td', format.format(bin.exits[j])));
        return row;
      }));
    }

    matrix.style.setProperty('--groups', bins.length);
    const labels = document.createElement('div');
    labels.append(...[axisUnits[axis], ...data.names].map(name => element('span', name)));
    matrix.replaceChildren(labels);
    bins.forEach((bin, i) => {
      const column = document.createElement('button');
      column.type = 'button';
      column.append(element('span', tick(i)));
      const description = [label(i), format.format(bin.n) + ' trials'];
      bin.settled.forEach((count, j) => {
        const value = share(count, bin.n);
        const cell = element('span', value);
        const level = percent(count, bin.n) / maximum;
        cell.style.backgroundColor = 'rgb(' + [240 - 218*level, 245 - 184*level, 249 - 150*level].join(',') + ')';
        cell.style.color = level > 0.676 ? '#fff' : '#000';
        column.append(cell);
        description.push(data.names[j] + ' ' + (bin.n ? value + '% settled' : 'unavailable'));
      });
      column.setAttribute('aria-label', description.join(', '));
      column.addEventListener('pointerenter', event => {
        if (event.pointerType === 'mouse' && !matrix.contains(document.activeElement)) select(i);
      });
      column.addEventListener('click', () => select(i));
      column.addEventListener('focus', () => select(i));
      column.addEventListener('keydown', event => {
        const last = bins.length - 1;
        const next = {ArrowRight:i+1, ArrowDown:i+1, ArrowLeft:i-1, ArrowUp:i-1, Home:0, End:last};
        if (!Object.hasOwn(next, event.key)) return;
        event.preventDefault();
        columns[Math.max(0, Math.min(last, next[event.key]))].focus();
      });
      columns.push(column);
      matrix.append(column);
    });
    select(selectedBin);
  }

  menu.addEventListener('change', () => { selectedBin = 0; render(); });
  tuning.addEventListener('change', render);
  buttons.forEach(button => button.addEventListener('click', () => {
    ceiling = button.dataset.ceiling;
    buttons.forEach(item => item.setAttribute('aria-pressed', String(item === button)));
    render();
  }));
  render();
  byId('study').hidden = false;
  byId('study-link').hidden = false;
  byId('method-number').textContent = '6';
})(window.StudyData);
