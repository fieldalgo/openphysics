// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0

// Adapt the thermal controller's existing request contract to one Worker per tab.
// The job below is local to this controller. No HTTP job or polling request is sent.
export function browserHeatTransport(url, {makeWorker = path => new Worker(path), onProgress = () => {}} = {}) {
  let worker, serial = 0, job;
  const pending = new Map();
  function disconnect(message) {
    worker?.terminate();
    worker = null;
    for (const call of pending.values()) call.reject(new Error(message));
    pending.clear();
  }
  function send(op, doc, identity) {
    if (!worker) {
      worker = makeWorker(url);
      worker.onmessage = ({data}) => {
        const call = pending.get(data?.id);
        if (!call) return;
        if (data.progress) { onProgress(data.progress); return; }
        pending.delete(data.id);
        if (data.ok) call.resolve(data.value);
        else call.reject(new Error(data.error?.message || 'The browser solver could not finish.'));
      };
      worker.onerror = () => disconnect('The browser solver could not load. Retry the calculation.');
      worker.onmessageerror = () => disconnect('The browser solver returned an unreadable message.');
    }
    return new Promise((resolve, reject) => {
      const id = ++serial;
      pending.set(id, {resolve, reject});
      try { worker.postMessage({id, op, doc, identity}); }
      catch (error) { pending.delete(id); reject(error); }
    });
  }
  return async function request(method, path, body) {
    if (method === 'GET' && path === '/api/capabilities') return send('capabilities');
    if (method === 'POST' && path === '/api/thermal/validate') {
      const {doc, ...identity} = body;
      return send('validate', doc, identity);
    }
    if (method === 'POST' && path === '/api/thermal/run') {
      const {doc, ...tags} = body;
      const id = 'browser-' + tags.client_revision + '-' + tags.request_seq;
      const identity = {...tags, kind:'thermal.steady2d', job:id, result_id:id + '-field'};
      job = {identity, result: send('run', doc, identity).then(value => ({value}), error => ({error}))};
      return identity;
    }
    if (job && method === 'GET') {
      const statusPath = '/api/jobs/' + job.identity.job;
      const current = job;
      if (path === statusPath) {
        const {error} = await current.result;
        return {...current.identity, status: error ? 'error' : 'done', error: error && {message:error.message}};
      }
      if (path === statusPath + '/result') {
        const completed = await current.result;
        if (job === current) job = null;
        if (completed.error) throw completed.error;
        return completed.value;
      }
    }
    throw new Error('Unknown browser heat request.');
  };
}

const stages = {
  runtime:'Starting Python in this tab…',
  packages:'Loading numerical packages…',
  engine:'Loading the OpenPhysics solver…',
  solve:'Solving steady heat conduction…',
};

// The native model tree, heat editor, field canvas and result inspector remain in use.
export function installBrowserHeatPanel({root, button, getPlate, setPlate, run, nativeUrl}) {
  document.body.classList.add('browser-heat-workspace');
  const badge = document.querySelector('.titlebar .badge');
  badge.textContent = 'Browser workspace';
  if (nativeUrl) {
    const link = document.createElement('a');
    link.className = 'browser-native-link';
    link.href = nativeUrl;
    link.textContent = 'Open local Studio';
    badge.after(link);
  }
  const form = document.createElement('form');
  form.className = 'browser-heat-settings';
  form.hidden = true;
  form.setAttribute('aria-label', 'Heat plate boundary temperatures');
  form.innerHTML = '<label>Left boundary (K)<input id="browser-heat-left" type="number" step="any" min="0" max="100000" required></label><label>Right boundary (K)<input id="browser-heat-right" type="number" step="any" min="0" max="100000" required></label>';
  const progress = document.createElement('output');
  progress.className = 'browser-heat-progress';
  progress.setAttribute('aria-live','polite');
  button.type = 'submit';
  button.onclick = null;
  form.append(button, progress);
  root.after(form);
  const fields = [...form.querySelectorAll('input')];
  const sides = ['left','right'];
  function commit() {
    const old = getPlate();
    const nextSides = {...old.sides};
    let changed = false;
    for (const [i, field] of fields.entries()) {
      if (field.disabled) continue;
      const value = field.valueAsNumber;
      field.setCustomValidity(Number.isFinite(value) && value <= 0 ? 'Enter a temperature greater than zero kelvin.' : '');
      if (!field.reportValidity()) return false;
      if (value !== old.sides[sides[i]].temperature) {
        nextSides[sides[i]] = {type:'temperature', temperature:value};
        changed = true;
      }
    }
    return !changed || setPlate({...old, sides:nextSides}, 'Boundary temperatures updated.');
  }
  fields.forEach(field => field.addEventListener('input', () => {
    field.setCustomValidity('');
    progress.textContent = 'Run study to calculate with these temperatures.';
  }));
  form.addEventListener('submit', event => { event.preventDefault(); if (commit()) run(); });
  return {
    refresh(plate, show, message) {
      form.hidden = !show;
      for (const [i, field] of fields.entries()) {
        const side = plate.sides[sides[i]];
        const fixed = side.type === 'temperature';
        field.disabled = !fixed;
        const value = fixed ? String(side.temperature) : '';
        // Background redraws must not discard a partially typed temperature.
        if (value !== field.dataset.modelValue) {
          field.dataset.modelValue = value; field.value = value; field.setCustomValidity('');
        }
        field.placeholder = fixed ? '' : side.type;
      }
      if (message) progress.textContent = message;
    },
    progress(stage) { if (stages[stage]) progress.textContent = stages[stage]; },
    message(text) { progress.textContent = text; },
  };
}
