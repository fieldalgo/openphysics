// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

export const GEOMETRY_FORMAT = 'openphysics-studio-geometry';
const $ = id => document.getElementById(id);
const dimension = n => Number.isFinite(n) && n >= 0.001 && n <= 10000;

export function readGeometry(doc) {
  if (doc.format !== GEOMETRY_FORMAT || doc.version !== 1 || doc.unit !== 'mm')
    throw new Error('Unsupported geometry file or length unit.');
  if (doc.rectangle === null) return null;
  const {width, height} = doc.rectangle || {};
  if (!dimension(width) || !dimension(height)) throw new Error('Rectangle dimensions must be between 0.001 and 10000 mm.');
  return {width, height};
}

function drawing(rect) {
  const scale = rect ? Math.min(435 / rect.width, 208 / rect.height) : 1;
  const w = rect ? rect.width * scale : 0, h = rect ? rect.height * scale : 0;
  const x = 90, y = 270;
  return `<svg class="geometry-drawing" viewBox="0 0 640 355" role="img" aria-label="${rect ? 'Rectangle, '+rect.width+' by '+rect.height+' millimetres' : 'Empty XY drawing plane'}">
    <defs><pattern id="geometry-grid" x="${x}" y="${y}" width="20" height="20" patternUnits="userSpaceOnUse"><path d="M20 0H0V20" fill="none" stroke="#dce5ef" stroke-width="1"/></pattern></defs>
    <rect width="640" height="355" fill="#f8fafd"/><rect width="640" height="355" fill="url(#geometry-grid)"/>
    <g stroke="#93a8be" stroke-width="1.2"><path d="M34 ${y}H605m-6 -3 6 3-6 3M${x} 316V27m-3 6 3-6 3 6" fill="none"/></g>
    ${rect ? `<rect x="${x}" y="${y-h}" width="${w}" height="${h}" fill="#4379ac" fill-opacity=".15" stroke="#2a5886" stroke-width="2"/>
    <g fill="#fff" stroke="#2a5886">${[[x,y],[x+w,y],[x+w,y-h],[x,y-h]].map(([cx,cy])=>`<rect x="${cx-3}" y="${cy-3}" width="6" height="6"/>`).join('')}</g>
    <g fill="#244865" font-size="13"><text x="${x+w/2}" y="${y+23}" text-anchor="middle">${rect.width} mm</text><text x="${x+w+12}" y="${y-h/2}">${rect.height} mm</text></g>` : ''}
    ${rect ? '' : '<rect id="rectangle-preview" fill="#4379ac" fill-opacity=".15" stroke="#2a5886" stroke-dasharray="4 3"/><circle id="sketch-origin" cx="90" cy="270" r="11" fill="#e7effc" stroke="#285db1"><title>Drag up and right to draw a rectangle</title></circle>'}
    <g fill="#536c82" font-size="12"><text x="609" y="${y+4}">X</text><text x="${x-5}" y="20">Y</text><text x="${x-14}" y="${y+16}">0</text></g>
  </svg>`;
}

// The empty plane has ten SVG units per millimetre; the authored rectangle then fits the view.
function bindRectangleDrag(onCreate) {
  const handle = $('sketch-origin'), outline = $('rectangle-preview'), svg = handle.ownerSVGElement;
  const origin = {x:handle.cx.baseVal.value,y:handle.cy.baseVal.value};
  let pointer = null;
  function size(event) {
    const point = new DOMPoint(event.clientX,event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    return {width:Math.max(0,Math.round(point.x-origin.x)/10),height:Math.max(0,Math.round(origin.y-point.y)/10)};
  }
  handle.onpointerdown = event => {
    if(event.button !== 0 || pointer !== null)return;
    pointer = event.pointerId; handle.setPointerCapture(pointer);
  };
  handle.onpointermove = event => {
    if(event.pointerId !== pointer)return;
    const {width,height} = size(event);
    for(const [key,value] of Object.entries({x:origin.x,y:origin.y-10*height,width:10*width,height:10*height}))outline.setAttribute(key,value);
  };
  handle.onpointerup = event => {
    if(event.pointerId !== pointer)return;
    const r = size(event); pointer = null; outline.removeAttribute('width');
    if(dimension(r.width) && dimension(r.height))onCreate(r);
  };
  handle.onlostpointercapture = () => {pointer=null;outline.removeAttribute('width');};
}

export function browserGeometryEditor({attachHeat, saveFile, message}) {
  let history = [null], index = 0, saved = 'null', page = 'geometry', filename = '';
  const rect = () => history[index];
  function displayedRect() {
    if (!rect() || !$('rectangle-form')) return rect();
    return {width:$('geometry-width').valueAsNumber,height:$('geometry-height').valueAsNumber};
  }
  const dirty = () => JSON.stringify(displayedRect()) !== saved;

  function commit(next) {
    if (JSON.stringify(next) === JSON.stringify(rect())) return;
    history.splice(++index, Infinity, next);
  }
  function choose(next) {
    if (page==='geometry' && rect() && $('rectangle-form')) {
      if (!$('rectangle-form').reportValidity()) return;
      commit(displayedRect());
    }
    page = next; render();
  }
  function render() {
    const r = rect(), physics = page === 'physics';
    $('view-title').textContent = 'Geometry';
    $('view-detail').textContent = 'XY plane · mm';
    $('canvas').innerHTML = drawing(r);
    if(!r)bindRectangleDrag(next => {commit(next);page='geometry';render();message('Rectangle created.');});
    $('tree').innerHTML = `<div class="pane-title">Model builder</div><div class="geometry-tree">
      <button type="button" data-geometry-page="geometry" aria-pressed="${!physics}">Geometry <small>${r ? '1' : '0'}</small></button>
      ${r ? '<button class="geometry-child" type="button" data-geometry-page="geometry">▭ &nbsp; Rectangle 1</button>' : ''}
      <button type="button" data-geometry-page="physics" aria-pressed="${physics}">Physics <small>0</small></button></div>`;
    $('tree').querySelectorAll('[data-geometry-page]').forEach(button => button.onclick = () => choose(button.dataset.geometryPage));
    $('inspector').innerHTML = physics ? `<h2>Physics</h2><p>${r ? 'Add an analysis to Rectangle 1.' : 'Create a rectangle to assign physics.'}</p>
      <button type="button" id="attach-heat" class="geometry-primary" ${r ? '' : 'disabled'}>Add heat transfer</button>
      <p>2D steady heat conduction</p>` : `<h2>${r ? 'Rectangle 1' : 'Geometry'}</h2>
      ${r ? '' : '<p>Drag the origin up and right, or enter dimensions below.</p>'}
      <form id="rectangle-form"><fieldset><legend>${r ? 'Dimensions' : 'New rectangle'}</legend>
      ${['width','height'].map(key=>`<label for="geometry-${key}">${key==='width'?'Width':'Height'} (mm)<input id="geometry-${key}" type="number" min="0.001" max="10000" step="any" required value="${r?.[key] ?? (key==='width' ? 30 : 20)}"></label>`).join('')}
      <button class="geometry-primary" id="apply-rectangle" type="submit">${r ? 'Apply dimensions' : 'Create rectangle'}</button></fieldset></form>
      ${r ? '<button id="remove-rectangle" type="button">Remove rectangle</button><hr><button id="choose-physics" type="button">Add physics…</button>' : ''}`;
    if (physics) $('attach-heat').onclick = () => {if (rect()) attachHeat(rect());};
    else {
      $('rectangle-form').onsubmit = e => {
        e.preventDefault();
        commit({width:$('geometry-width').valueAsNumber, height:$('geometry-height').valueAsNumber});
        render();
        message('Rectangle dimensions applied.');
        $('choose-physics').focus({preventScroll:true});
      };
      if (r) {
        $('remove-rectangle').onclick = () => {commit(null); render();};
        $('choose-physics').onclick = () => {
          choose('physics'); $('attach-heat')?.focus({preventScroll:true});
        };
      }
    }
    $('project').textContent = filename || 'Untitled model';
    $('sequence').textContent = 'No physics assigned';
    $('status').textContent = r ? '1 rectangle · XY plane' : 'Empty model · XY plane';
    $('autosave-status').textContent = dirty() ? 'Unsaved geometry' : filename || 'New model';
    $('undo-edit').disabled = index === 0;
    $('redo-edit').disabled = index === history.length - 1;
  }
  return {
    render, dirty, choose,
    undo() { if (index > 0) {index--; page='geometry'; render();} },
    redo() { if (index + 1 < history.length) {index++; page='geometry'; render();} },
    open(r, name) { history = [r]; index = 0; filename = name; saved = JSON.stringify(r); page='geometry'; render(); },
    async save(saveAs) {
      if (rect() && $('rectangle-form')) {
        if (!$('rectangle-form').reportValidity()) return {written:false};
        commit(displayedRect());
      }
      const snapshot = rect();
      const doc = {format:GEOMETRY_FORMAT, version:1, unit:'mm', rectangle:snapshot};
      const result = await saveFile(JSON.stringify(doc,null,2), filename || 'geometry.json', {saveAs});
      if (result.written) {
        saved = JSON.stringify(snapshot); filename = result.name; render();
        message('Geometry saved to '+filename+'.');
      } else if (result.message) message(result.message);
      return result;
    },
  };
}
