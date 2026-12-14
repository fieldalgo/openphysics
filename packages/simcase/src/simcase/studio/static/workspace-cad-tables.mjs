// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Temperature tables of a material property (cad_document_v14.md sections 3 and 4): the editor's rows,
// the table they make, and a small plot. The table's rules (2 to 64 points, temperatures strictly
// increasing in [1, 5000] K, values in the property's range) are the reader's, track A's; this module
// only turns what the user typed into {kelvin, values} and says, in words, which cell is not a number,
// so that the reader's refusal names a table the user actually wrote.

/** The properties that take a table, with their unit, in the order Studio shows them. */
export const TABLE_UNITS = Object.freeze({electrical_conductivity: 'S/m', young_modulus: 'Pa', thermal_expansion: '1/K'});

/** A property value that is a table {kelvin, values} (version 14), not a number. */
export const isTable = value => !!value && typeof value === 'object' && Array.isArray(value.kelvin) && Array.isArray(value.values);

/** The editor's rows of a table, or of a number (two rows at 293.15 and 393.15 K holding it), or of nothing (two empty rows). */
export function tableRows(value) {
  if (isTable(value)) return value.kelvin.map((k, i) => [String(k), String(value.values[i] ?? '')]);
  if (Number.isFinite(value)) return [['293.15', String(value)], ['393.15', String(value)]];
  return [['', ''], ['', '']];
}

/**
 * The table of the editor's rows [[kelvin text, value text], ...]: rows with both cells empty are left
 * out, every other cell must be a finite number. Answers {table} or {problem: {en, ko}} naming the first
 * cell that is not (row numbers as shown, from 1). The order and ranges are the reader's to check.
 */
export function rowsTable(rows) {
  const kelvin = [], values = [];
  for (const [i, [k, v]] of rows.entries()) {
    if (String(k).trim() === '' && String(v).trim() === '') continue;
    for (const [text, en, ko] of [[k, 'temperature', '온도'], [v, 'value', '값']]) {
      const x = String(text).trim() === '' ? NaN : Number(text);
      if (!Number.isFinite(x)) return {problem: {en: `Row ${i + 1}: the ${en} is not a number.`, ko: `${i + 1}행: ${ko}이(가) 수가 아닙니다.`}};
    }
    kelvin.push(Number(k)); values.push(Number(v));
  }
  return {table: {kelvin, values}};
}

/**
 * The points of a table's plot in a box of width w and height h (SVG coordinates, y down), with the
 * temperature and value ranges shown. A flat table is drawn mid-height. null without two points.
 */
export function tablePlot(table, w = 240, h = 120, pad = 8) {
  if (!isTable(table) || table.kelvin.length < 2) return null;
  const k0 = Math.min(...table.kelvin), k1 = Math.max(...table.kelvin), v0 = Math.min(...table.values), v1 = Math.max(...table.values);
  const x = k => k1 > k0 ? pad + (k - k0) / (k1 - k0) * (w - 2 * pad) : w / 2;
  const y = v => v1 > v0 ? h - pad - (v - v0) / (v1 - v0) * (h - 2 * pad) : h / 2;
  return {points: table.kelvin.map((k, i) => [x(k), y(table.values[i])]), kelvin: [k0, k1], values: [v0, v1]};
}

const svgNS = 'http://www.w3.org/2000/svg';
const num = x => String(Number(Number(x).toPrecision(4)));

/**
 * Mount the table editor of property `key` of material `material` in `host`: a grid of K and value with
 * Add row and Remove, a plot, Apply table and Use a number. apply(value, label) receives the table, or
 * the number of the first row for Use a number; problems are said in `say({en, ko})`.
 */
export function mountTableEditor(host, {material, key, value, word, apply, say, disabled = false}) {
  const el = (tag, props = {}, ...children) => {const n = document.createElement(tag); for (const [k, v] of Object.entries(props)) {if (k === 'dataset') Object.assign(n.dataset, v); else if (k in n) n[k] = v; else n.setAttribute(k, v);} n.append(...children); return n;};
  const unit = TABLE_UNITS[key] ?? '';
  const rows = tableRows(value);
  const box = el('div', {className: 'cad-table-editor', dataset: {material, property: key}});
  const grid = el('table', {}), plot = document.createElementNS(svgNS, 'svg');
  plot.setAttribute('viewBox', '0 0 240 120'); plot.setAttribute('width', '240'); plot.setAttribute('height', '120');
  plot.setAttribute('role', 'img'); plot.classList.add('cad-table-plot');
  const head = el('tr', {}, el('th', {}, word('Temperature (K)', '온도 (K)')), el('th', {}, word(`Value (${unit})`, `값 (${unit})`)), el('th', {}));
  const draw = () => {
    grid.replaceChildren(head);
    rows.forEach((row, i) => {
      const cell = (j, label) => {const input = el('input', {type: 'text', inputMode: 'decimal', value: row[j], 'aria-label': label, disabled, dataset: {row: String(i), column: j ? 'value' : 'kelvin'}});
        input.oninput = () => {row[j] = input.value; drawPlot();}; return input;};
      const remove = el('button', {type: 'button', disabled: disabled || rows.length <= 2, 'aria-label': word(`Remove row ${i + 1}`, `${i + 1}행 삭제`)}, '×');
      remove.onclick = () => {rows.splice(i, 1); draw();};
      grid.append(el('tr', {}, el('td', {}, cell(0, word(`Temperature of row ${i + 1} (K)`, `${i + 1}행 온도 (K)`))),
        el('td', {}, cell(1, word(`Value of row ${i + 1} (${unit})`, `${i + 1}행 값 (${unit})`))), el('td', {}, remove)));
    });
    drawPlot();
  };
  const drawPlot = () => {
    plot.replaceChildren();
    const t = rowsTable(rows), p = t.table && tablePlot(t.table);
    if (!p) {plot.setAttribute('aria-label', word('No plot: fewer than two points', '그래프 없음: 점이 둘보다 적음')); return;}
    const line = document.createElementNS(svgNS, 'polyline');
    line.setAttribute('points', p.points.map(q => q.join(',')).join(' ')); line.setAttribute('fill', 'none'); line.setAttribute('stroke', 'currentColor');
    plot.append(line);
    for (const [x, y] of p.points) {const c = document.createElementNS(svgNS, 'circle'); c.setAttribute('cx', x); c.setAttribute('cy', y); c.setAttribute('r', '2.5'); plot.append(c);}
    plot.setAttribute('aria-label', word(`${num(p.values[0])} to ${num(p.values[1])} ${unit} from ${num(p.kelvin[0])} to ${num(p.kelvin[1])} K, linear between points`,
      `${num(p.kelvin[0])}~${num(p.kelvin[1])} K에서 ${num(p.values[0])}~${num(p.values[1])} ${unit}, 점 사이는 선형`));
  };
  const add = el('button', {type: 'button', disabled}, word('Add row', '행 추가'));
  add.onclick = () => {if (rows.length < 64) {rows.push(['', '']); draw();}};
  const save = el('button', {type: 'button', disabled, dataset: {action: 'apply-table'}}, word('Apply table', '표 적용'));
  save.onclick = () => {const t = rowsTable(rows); if (t.problem) return say(t.problem); apply(t.table);};
  const number = el('button', {type: 'button', disabled, dataset: {action: 'use-number'}}, word('Use a number (the first value)', '수 사용(첫 값)'));
  number.onclick = () => {const t = rowsTable(rows); if (t.problem) return say(t.problem); if (!t.table.values.length) return say({en: 'Enter a value first.', ko: '먼저 값을 입력하세요.'}); apply(t.table.values[0]);};
  box.append(grid, plot, el('p', {}, add, ' ', save, ' ', number),
    el('p', {className: 'cad-table-note'}, word('Linear between points; a temperature outside the table is refused, not extrapolated. A last point with the same value holds it constant.',
      '점 사이는 선형입니다. 표 밖의 온도는 외삽하지 않고 거부합니다. 같은 값의 마지막 점을 두면 일정하게 유지됩니다.')));
  draw();
  host.append(box);
  return box;
}
