// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Browser check of Studio CAD editing (cad_document_v4.md section 7, cad_document_v5.md sections 4, 5
// and 9), in Chromium through Playwright, against a running Studio with the CAD worker:
//   python -m simcase.studio --no-browser --port 8765 &   (OPENPHYSICS_CAD_WORKER set)
//   node tools/studio_browser/cad_browser.mjs http://127.0.0.1:8765 out-dir
// A local check, not wired into CI: it needs Playwright with a Chromium it can launch and the CAD worker.
// K  keyboard only, on the Dimensioned sketch card (read as version 6): select a side in the face list,
//    Tab to the temperature of the Conditions on selected faces section (kind fixed temperature),
//    type it and apply it, then Undo and Redo, with no pointer or mouse event (0 allowed); one
//    history entry per action.
// C  the 3D canvas: drawn (more than 8 colours), arrow keys rotate it (the image changes and View
//    direction reads Rotated view), a click on the solid selects that face in the face list.
// S  the version 5 sketcher mounted in the Studio page with a version 5 document: a line drawn with
//    two clicks whose end snaps onto an existing point writes one coincident constraint in the same
//    edit; Esc cancels a started line; a sketch on an extrusion start cap names its mirrored y.
// T  the feature tree on the same page: rows in order with the sketch under its feature; without
//    document operations it is read-only; with an injected delete, Delete hands its document and its
//    bilingual label to apply.
// P  the version 6 physics panels (cad_document_v6.md sections 4-6 and 9) mounted on the same page
//    with a two-layer wall and its protocol 5 reply, with stub operations: adding a material, setting
//    a body's material and separating the pair each hand apply one document and one bilingual label;
//    deleting a material in use and a thermal kind on a covered face are refused in words; Replace
//    names the condition the face left; a pair whose contact is unknown reads so, and its bodies'
//    faces read cover unknown; the current run's tables and an earlier run with what changed.
// CC stage 7c (cad_stage7c.md sections 1.4 and 1.5): the contact rows of a change mounted with a session
//    holding an ambiguous and an appeared row: the flagged row comes first with Keep separated and Make
//    bonded, the warning names the state the run uses, Make bonded hands apply setInterfaceState's
//    document and confirms the row; Replace… on a part definition's STEP file hands apply the part edit
//    (editCadPart with replaceCadFile) with the contacts matched over every instance of the part.
// CU stage 7c on the real worker: a part document importing two touching boxes from one STEP file; Replace…
//    with the second box moved 2 mm along the contact flags the pair changed; Undo takes the flag back
//    with the file, and Redo brings it back (the flags live in the history entry); the same file numbered
//    anew remaps both imports, says so, and leaves the held face to pick again, which the face list does;
//    a file numbered anew whose solids also changed size is refused in words, and nothing changes.
// R  a real version 6 steady heat run in the Studio page: two 10 W/(m·K) boxes in series along x
//    (20 and 10 mm long, 10 × 5 mm section, bonded over 50 mm²) opened from a session file, 300 K and
//    320 K on the outer ends. One-dimensional conduction gives 10 · 50e-6 · 20 / 0.03 = 1/3 W and
//    313.333 K at the contact, which P1 reproduces exactly; Results shows them per face, condition,
//    interface and body. Separating the pair makes the run an earlier one (changed: physics).
// V  version 7 (cad_document_v7.md sections 3, 4, 6, 7 and 9), needing the stage 5a worker and
//    routes: File > Export > STEP file of the two-box model saves "Two boxes.step" with two solids;
//    File > Import CAD file in a fresh tab lists both (20 x 10 x 5 and 10 x 10 x 5 mm) and imports them as
//    a new model "Two boxes" in one history entry (12 faces, 1500 mm3); a file with a control
//    character is refused before any request; Pick edges then a click near an edge picks one
//    referenced edge and draws it; a 1 mm fillet on it removes (1 - pi/4) x 1 x L of volume for its
//    length L (5, 10 or 20 mm), as one "Add fillet" entry.
// X  version 8 (cad_document_v8.md sections 4 and 5), needing the stage 5b worker: on a 20 x 10 x 5 mm box
//    opened from a session file, a 1 mm shell open at the top previews as 1000 - 18 x 8 x 4 = 424 mm3
//    (screenshot x-shell-preview.png) and records nothing, then Apply records one "Add shell" entry; on the
//    box with a 1 mm-radius cut through it at (3, 5), a linear pattern along XY x of 3 at 5 mm previews
//    and applies as 1000 - 15 pi mm3, its two copies named pattern/1 and pattern/2; drafting the
//    x = 20 side 5 degrees about XY gives the contract's 1000 - 1/2 x 5^2 x tan 5 x 10 mm3, and about a
//    workplane on the start face (outward normal -z, so the pull is -z) 1000 + the same wedge, the
//    workplane and the draft one "Add draft" entry that one Undo removes.
// Y  version 10 (cad_document_v10.md sections 5, 6 and 10), needing the stage 6a server: a 20 x 10 x 5 mm
//    bar (σ 1e5 S/m, ρ 2000 kg/m3, c 500 J/(kg K)) with 0.1 V and 0 V on its ends and no thermal condition.
//    Its Joule study runs as a job whose progress is shown; the result gives R = L / (σ A) = 4 mΩ,
//    P = V² / R = 2.5 W and, every face insulated, a uniform 300 K + P t / (ρ c V) = 310 K at t = 4 s; the
//    potential map runs 0–0.1 V. An electric study added in the Studies panel (one Undo step) runs
//    for the same resistance, and a long run cancelled at once saves nothing and says so.
// AS version 13 (cad_document_v13.md sections 4-8), needing the stage 7a worker and server: Studio's
//    Heater block (a 20 x 10 x 5 mm plate inst3 fixed, a 10 x 10 x 5 mm heater inst4 on it, a second
//    plate inst5 on that) opened from a session file shows 3 instances, 18 qualified faces and 6
//    degrees of freedom (x, y and a turn about z for inst4 and inst5). inst5 picked in the list is the
//    one placed: z 20 comes back at z 10, where mate ac8 holds it, and says nothing moved. Deleting
//    ac8 frees inst5 (9 degrees of freedom); a mate from the two faces picked in the face list brings
//    back 6. Replacing inst4's part by the plate leaves its two mates to confirm, each offered its
//    same-named face; the faces picked in the list resolve them (6 again). A fixed temperature on an
//    instance face is one condition on that qualified face. File > Export > STEP file is refused in
//    words before any request (no download). Changing the length unit to cm writes inst5's placement in cm,
//    a tenth of its mm values, the assembly still solved to 6 degrees of freedom and nothing left to confirm.
//    Duplicating inst4's part and replacing inst4's part by the copy, which no instance shows yet, offers
//    each of its two mates its same-named face (the part definition replayed alone).
// TB version 14 (cad_document_v14.md sections 4, 5 and 10) in the Studio page, through Studio's version 14
//    operations on a 20 x 10 x 5 mm bar: a conductivity table edited in the materials panel (a row added,
//    applied as one labelled edit, a cell that is not a number named), the coupling of a Joule study
//    (fields applied, the notice that no table is in use, a value out of range worded) and of a
//    thermo-structural study (the thermoelastic heat over the steady heat said to be inert), and the
//    iteration history, thermoelastic heat and thermal strain of a cad-structural-v3 record, and its structure
//    at each saved time (a time slider from t_end, the stress range over every time).
// TJ version 14 coupled Joule runs on the stage 7b server (cad_document_v14.md sections 9 and 10): a 20 x 10 x 5
//    mm bar, 0.1 V across its length, both ends at 300 K, its conductivity a table falling from 1.2e5 S/m at
//    250 K to 6.1e4 at 500 K (1e5 at 300 K). At a uniform 300 K the resistance would be L / (σ A) = 4 mΩ; the
//    current heats the bar, σ falls, so the coupled run's resistance is above 4 mΩ. A steady run converges and
//    shows its iteration history; a transient run (4 s in 4 steps) shows its iterations per step and each
//    body's Joule heat over the step. Each run's estimate gives the typical count (8 for the steady coupled Joule
//    run, 3 per step for the transient one) and the time at the iteration limit of 50.
// TS version 14 coupled thermo-elasticity on the stage 7b server (cad_document_v14.md sections 9 and 10): a 20 x
//    10 x 5 mm steel bar fixed at x = 0, its x = 20 end held at 400 K, warming from 300 K for 4 s in 4 steps; α a
//    table from 1.1e-5 /K at 250 K to 1.3e-5 at 500 K; a thermo-structural study stress-free at 300 K with the
//    thermoelastic heat. The run converges per step; its structure keeps all 5 saved times (a time slider from
//    t = 4 s, a map on the deformed shape); the expanding body takes heat (thermoelastic heat below 0); the
//    thermal strain lies above 0 and below the integral of α from 300 to 400 K, (1.14e-5 + 1.22e-5) / 2 x 100 =
//    1.18e-3, the strain of a tetrahedron at 400 K.
// L  the Korean page: a refusal shown with cadText reads its Korean from data-cad-ko.
// WR the CAD wrap-up checks (2026-12-21): a CAD card opened from the Library replaces the opening "Choose a
//    model to begin" in Messages; the conditions list names electric and structural kinds with their values
//    (in English and Korean); a study run in the steady heat list cannot be recomputed there, which had
//    replaced its record with a steady heat one, while a steady run still can.
// SI STEP import messages (CAD stage 8, item 0): importing the two solids of two_solids.step into a new tab
//    says so in Messages, in English and in Korean, naming the new model and its bodies (Messages kept the
//    opening "Choose a model to begin"); importing box_mm.step into the open model names that model and the
//    new body; an import whose replay the worker refuses shows the refusal and leaves Messages as it was (it
//    used to say the import was made). An open shell (box_missing_face.step) in the solid list shows no volume ("—", where it showed
//    0) and says why it cannot be imported. The solid list of nist_ctc_05_asme1_rd.stp (a long schema line)
//    shows all its columns inside the dialog at 1440 and 700 px, where a 480 px dialog hid Volume, Area and
//    Size behind a horizontal scroll.
// SD STEP import diagnostics (CAD stage 8, item 1): the solid list of nist_ctc_05_asme1_rd.stp sums up the
//    file (2 solids, 1 can be imported, 1 open single face, 47 faces split a surface with a neighbour), marks each solid's status with
//    a symbol and a word, says the open face is a sheet to leave out, and explains under the part that the
//    0.187 % gap between the file's stated area and the solids read is that sheet's 1612.9 mm²; in Korean too.
//    box_vertex_off.step's solid "May not import: it needs a repair that has not been tried" with worded notes, and the kernel's own test text
//    is no longer shown; the surface kinds of grooved_two_bands.step are listed under its face count.
// SO version 16 sections 4.4 and 4.5 (CAD stage 8): box_mm.step with its top lifted 0.05 mm lists as an open solid with
//    its free edges, loops, largest gap and the worker's estimate of the sewing gap, worded as an estimate;
//    nist_ctc_01_asme1_rd.stp is repaired on import (seam edges), with its colour and layer under its name and the
//    reader's text behind "The file reader's own words (English)"; in English and Korean.
// SA version 16 sections 4.1 and 4.3 (CAD stage 8): importing nist_ctc_01_asme1_rd.stp writes its name and colour into
//    the import, which the tree shows (name and swatch) and a saved session reopens with; Replace… by the same file
//    with the solid's colour made red keeps the import's colour and names the file's, in English and Korean.
// SP version 16 sections 4.4, 5 and 6 (CAD stage 8c, 8d), before the worker has the features: box_mm.step with its top
//    lifted 0.05 mm offers "Import with a repair at a sewing gap of about 0.05 mm", which makes the open solid pickable; a
//    version 16 model's "Clean-up and regions" proposes 0.05 x the mesh size for each defeature size, switches its
//    fields by kind, refuses a sewing gap above 1 mm in words, and previews a valid repair: refused by name with Apply
//    off by a worker that reads repair and does not build it, or "Nothing to repair" with Apply on by one that builds it;
//    in English and Korean.
// SQ version 16 section 5.1 (CAD stage 8c) on a worker that builds repair: a surface model is offered no repair;
//    box_missing_face.step is imported with a repair that covers its missing face, in one history entry (a closed
//    box of 1,000 mm³); the repair's gap edited in the tree is previewed, applied and undone; a second repair that
//    needs nothing says so and needs no confirmation; the lifted box repaired at its estimate is closed exactly by
//    extending its walls (1,010 mm³), which the tree says, in English and Korean.
// SX version 16 sections 5.1, 5.2, 6.1 and 6.2 on a worker that builds all four: a plate's holes, fillets and chamfer
//    found as groups, one kept and the rest applied after the confirmation; a hole the kernel cannot remove named in
//    the refusal and kept by the button below it; a box enclosure around a cube; the cavity of a hollow box's one void
//    ("of 1"); a repair that closed an inset top exactly by extending it, said in the tree and in a preview, also when
//    imported through the dialog's offer at the listing's estimate; a lid both inset and lifted, sewn by the kernel with
//    its grown tolerance said in the tree; in English and Korean.
// SR refusals of the public STEP corpus (CAD stage 8): a file with no solid (no_solid.step) says what the file may
//    hold and to export a solid; a worker timeout while meshing (answered by the mesh route) says it was the
//    preparation for meshing, its limit, and to export a simpler part; in English and Korean.
// SG IGES import (CAD stage 8b; cad_document_v16.md sections 3 and 4.6): files written card by card by
//    tests/simcase/cad_iges_cards.py (the worker's). A 20 x 10 x 5 mm box lists as "Import IGES" with
//    the unit read (mm), imports as a body of 1000 mm³ and meshes; the same box in inches lists "in" and is
//    50.8 x 25.4 x 12.7 mm; a box sewn from trimmed surfaces says its faces carry the translation's numbers; a
//    Compressed ASCII file, a model space scale of 2 and a mirroring transform are refused in words; English
//    and Korean. A file numbered with zeros (S0000001) lists as IGES, and an assembly of 308/408/402 lists its
//    solids under the file's products (Fixture › Plate, Fixture › Peg twice) and one outside them. A box with a
//    vertex 0.01 mm off its edges, which the kernel's check fails, shows its volume and area as uncertain.
// LT long CAD requests (CAD stage 8): a file's solid list, a mesh and an import's replay, each held back by the page's
//    route so that it waits: the bar shows what runs, its seconds and the limit for this file or model, and Stop ends
//    the wait with nothing imported and the model unchanged (the same tree and Undo), said in words; a request that
//    answers at once shows no bar; in English and Korean.
// CP the customer's path with an imported part (CAD stage 8): a plate with holes, fillets and a chamfer, written to STEP by
//    the worker, is imported with File › Import CAD file…; Clean-up and regions removes its holes to 4 mm, fillets and
//    chamfers to 1.5 mm (5 groups, confirmed before Apply) and adds a box enclosure of air 5 mm around it; Materials
//    adds aluminium and air, the bodies take them and the plate 1 MW/m³; the enclosure's six outer faces, selected with
//    one button, are held at 300 K; the volume mesh is made at 3 mm; Run steady heat answers a run from 300 K up; in English and Korean.
// EO second-order elements in structural studies (cad_document_v16.md section 15, draft), on a server that solves them:
//    the shared fixture's plate with a structural study at element_order 2 shows Element order 2 and what it costs
//    (the ratio before a mesh, then the unknowns the run's mesh gives exactly); the run says it solved at second order
//    with its edge nodes, and that the stresses are element means; Element order set to first order and applied runs a
//    first-order study (no order line, the means line still); a study refused with CAD_ELEMENT_ORDER (a Young's modulus
//    table) is worded by its reason; in English and Korean.
// WG WebGL contexts of the results maps: with a structural and a thermo-structural run whose maps are shown, 24
//    face clicks and 12 language changes (each a full render) create at most 8 WebGL contexts in all, and the
//    main 3D view (cad-canvas) keeps its context and still draws; each render used to make new map viewers
//    until the browser dropped the oldest context, the main view's.
// WX VTU exports of runs with and without saved maps: a transient heat run's "Results (VTU per saved time,
//    ZIP)" downloads a ZIP holding one fields_<k>.vtu per saved time and fields.pvd (its request leaves
//    time_index out; -1 was refused, and the refusal saved as the file); a thermo-structural run, whose field
//    keeps one map, offers "Results (VTU)" and downloads one VTU. A refusal, which the server answers with
//    HTTP 200 and JSON, is worded beside the buttons and saves no file (it used to be saved as the file).
// BK a buckling study run for real (version 17 section 17) on a steel column 80 × 6 × 4 mm: the first two factors
//    against Euler's cantilever, the shapes drawn (and still drawn at their size after a sweep), the VTU with every
//    shape, the Materials marks with Young's modulus missing, a yield strength of 8.2 MPa typed in Materials and its
//    warning, a load 1,000 times larger and its warning, a load of 0 said before the run and refused (in Korean), and a
//    sweep of the length whose first factor goes as 1 / L². Screenshots bk-buckling-*.png.
// Writes report.json and screenshots; exits non-zero when a check fails.
import {createRequire} from 'node:module';
import {execFileSync} from 'node:child_process';
import {mkdir, readFile, writeFile} from 'node:fs/promises';
import {join} from 'node:path';

const require = createRequire(import.meta.url);
const {chromium} = require('playwright');
const base = process.argv[2] || 'http://127.0.0.1:8765';
const out = process.argv[3] || 'cad-browser';
await mkdir(out, {recursive: true});
const report = {base, checks: {}};
const fail = [];
const check = (name, ok, detail) => { report.checks[name] = {ok: !!ok, ...detail}; if (!ok) fail.push(name); console.log(`${ok ? 'ok  ' : 'FAIL'} ${name} ${JSON.stringify(detail)}`); };

const browser = await chromium.launch();
try {
  const page = await browser.newPage({viewport: {width: 1440, height: 900}});
  const errors = [];
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
  page.on('pageerror', e => errors.push(String(e)));
  // every pointer and mouse event the page sees, counted before any page script runs
  await page.addInitScript(() => {
    window.__pointer = 0;
    for (const type of ['pointerdown', 'pointerup', 'mousedown', 'mouseup', 'click'])
      addEventListener(type, e => { if (e.isTrusted && (type !== 'click' || e.detail > 0)) window.__pointer++; }, true);
  });
  await page.goto(base + '/workspace?card=cad-sketch&fresh=1&lang=en');
  await page.waitForSelector('#cad-face-list button', {timeout: 30000});

  // ---- K: keyboard-only condition editing ----
  const face = 'body1/extrude1/sketch1/side/right';
  // move focus with Tab only until test(arg) holds in the page
  const tabTo = async (test, arg, limit = 300) => {
    for (let i = 0; i < limit; i++) {
      if (await page.evaluate(test, arg)) return true;
      await page.keyboard.press('Tab');
    }
    return false;
  };
  const undoText = () => page.evaluate(() => [...document.querySelectorAll('button')].find(b => /^Undo/.test(b.title || ''))?.title ?? null);
  const historyBefore = await undoText();
  const reached = await tabTo(f => document.activeElement?.dataset?.face === f, face);
  await page.keyboard.press('Enter');
  const pressed = await page.evaluate(f => document.querySelector(`[data-face="${f}"]`)?.getAttribute('aria-pressed'), face);
  const toInput = await tabTo(() => document.activeElement?.closest?.('#cad-condition-form') && document.activeElement.dataset.field === 'kelvin', null, 120);
  await page.keyboard.type('320');
  await page.keyboard.press('Enter');
  await page.waitForSelector('[data-condition]', {timeout: 20000});
  const legend = await page.evaluate(() => document.querySelector('[data-condition] legend')?.textContent);
  const historyAfter = await undoText();
  // Undo and Redo by keyboard: reach the buttons with Tab
  const reachButton = name => tabTo(n => (document.activeElement?.title || document.activeElement?.textContent || '').trim().startsWith(n), name);
  const undoReached = await reachButton('Undo');
  await page.keyboard.press('Enter');
  await page.waitForFunction(() => !document.querySelector('[data-condition]'), null, {timeout: 20000}).catch(() => {});
  const undone = await page.evaluate(() => !document.querySelector('[data-condition]'));
  const redoReached = await reachButton('Redo');
  await page.keyboard.press('Enter');
  await page.waitForSelector('[data-condition]', {timeout: 20000}).catch(() => {});
  const redone = await page.evaluate(() => document.querySelector('[data-condition] legend')?.textContent ?? null);
  const pointer = await page.evaluate(() => window.__pointer);
  check('K keyboard-only condition editing', reached && pressed === 'true' && toInput && /320 K/.test(legend ?? '') && undoReached && undone && redoReached && /320 K/.test(redone ?? '') && pointer === 0,
    {reached, pressed, toInput, legend, historyBefore, historyAfter, undone, redone, pointerEvents: pointer});
  await page.screenshot({path: join(out, 'k-condition.png')});

  // ---- C: the 3D canvas ----
  const canvas = page.locator('#cad-canvas');
  const colours = async () => { const png = await canvas.screenshot(); return {png, n: await page.evaluate(async b64 => {
    const img = new Image(); img.src = 'data:image/png;base64,' + b64; await img.decode();
    const c = new OffscreenCanvas(img.width, img.height), g = c.getContext('2d'); g.drawImage(img, 0, 0);
    const d = g.getImageData(0, 0, img.width, img.height).data, seen = new Set();
    for (let i = 0; i < d.length; i += 16) seen.add((d[i] << 16) | (d[i + 1] << 8) | d[i + 2]);
    return seen.size; }, png.toString('base64'))}; };
  const first = await colours();
  await canvas.focus();
  for (let i = 0; i < 6; i++) await page.keyboard.press('ArrowLeft');
  await page.waitForTimeout(200);
  const turned = await colours();
  const view = await page.evaluate(() => document.querySelector('#cad-view')?.value);
  const box = await canvas.boundingBox();
  await page.mouse.click(box.x + box.width / 2, box.y + box.height / 2);
  await page.waitForTimeout(200);
  const picked = await page.evaluate(() => [...document.querySelectorAll('#cad-face-list button[aria-pressed="true"]')].map(b => b.dataset.face));
  check('C 3D canvas drawn, rotated by keys and picked', first.n > 8 && !first.png.equals(turned.png) && view === 'orbit' && picked.length === 1,
    {colours: first.n, changedByKeys: !first.png.equals(turned.png), view, picked});
  await page.screenshot({path: join(out, 'c-canvas.png')});

  // ---- S and T: the version 5 sketcher and tree mounted in the Studio page ----
  const result = await page.evaluate(async () => {
    const S = await import('/workspace-assets/workspace-cad-sketcher.mjs');
    const T = await import('/workspace-assets/workspace-cad-tree.mjs');
    const rect = (id, plane) => ({op: 'sketch', id, plane, points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [40, 0]}, {id: 'c', xy: [40, 20]}, {id: 'd', xy: [0, 20]}],
      lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}],
      arcs: [], circles: [], constraints: [{id: 'origin', kind: 'origin', point: 'a'}]});
    const doc = {format: 'openphysics-cad', version: 5, name: 'Part', unit: 'mm', next_id: 4, workplanes: [{id: 'wp4', on_face: 'body3/extrude2/sketch1/start', offset: 0}],
      commands: [rect('sketch1', 'XY'), {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 6, flip: false},
        {op: 'sketch', id: 'sketch5', plane: 'wp4', points: [], lines: [], arcs: [], circles: [], constraints: []}], conditions: []};
    const host = document.createElement('div'); host.id = 'v5-check'; host.style.cssText = 'position:fixed;inset:40px;background:#fff;z-index:9999;overflow:auto;width:700px';
    document.body.append(host);
    const applied = [];
    const state = {};
    const mount = (d, id) => { host.replaceChildren(); return S.mountSketcher(host, d, {sketches: {[id]: {degrees_of_freedom: 4, free: ['b', 'c'], conflicting: [], redundant: []}}}, id,
      {word: en => en, apply: (next, label) => applied.push({next, label}), state}); };
    mount(doc, 'sketch1');
    const note = document.querySelector('#cad-plane-axes')?.textContent;
    const diagnostics = document.querySelector('#cad-sketch-diagnostics');
    window.__v5 = {doc, applied, state, mount, T};
    return {note, diagnostics: diagnostics?.textContent, diagnosticsKo: diagnostics?.getAttribute('data-cad-ko'),
      startCap: (() => { mount(doc, 'sketch5'); const n = document.querySelector('#cad-plane-axes'); const r = {text: n?.textContent, mirrored: n?.dataset.mirrored}; mount(doc, 'sketch1'); return r; })()};
  });
  // draw a line by clicking: start in open space, end onto point c (40, 20)
  await page.click('#cad-sketcher [data-tool="line"]');
  const at = async xy => page.evaluate(([x, y]) => {
    const svg = document.querySelector('#cad-sketch-canvas'), m = svg.getScreenCTM(), p = new DOMPoint(x, -y).matrixTransform(m);
    return [p.x, p.y]; }, xy);
  const [sx, sy] = await at([10, 25]);
  await page.mouse.click(sx, sy);
  const started = await page.evaluate(() => window.__v5.state.pending.length);
  await page.keyboard.press('Escape');
  const cancelled = await page.evaluate(() => ({started: 0, pending: window.__v5.state.pending.length, applied: window.__v5.applied.length}));
  cancelled.started = started;
  await page.mouse.click(sx, sy);
  const [ex, ey] = await at([40.3, 20.2]);
  await page.mouse.click(ex, ey);
  const drawn = await page.evaluate(() => {
    const last = window.__v5.applied.at(-1), s = last?.next.commands[0];
    return {count: window.__v5.applied.length, label: last?.label, lines: s?.lines.length, added: s?.constraints.slice(1)};
  });
  check('S sketcher: snap writes coincident in the same edit; Esc cancels; mirrored y named',
    cancelled.started === 1 && cancelled.pending === 0 && cancelled.applied === 0 && drawn.count === 1 && drawn.lines === 5 && drawn.added.length === 1 && drawn.added[0].kind === 'coincident'
      && drawn.added[0].points[0] === 'c' && drawn.label?.ko === '선 그리기' && /sketch x → \+X, sketch y → \+Y/.test(result.note)
      && result.startCap.mirrored === 'sketch1' && /y → −Y/.test(result.startCap.text) && /4 degrees of freedom left; not yet fixed: b, c/.test(result.diagnostics) && /자유도가 4개/.test(result.diagnosticsKo ?? ''),
    {cancelled, drawn, note: result.note, startCap: result.startCap, diagnostics: result.diagnostics, diagnosticsKo: result.diagnosticsKo});
  await page.screenshot({path: join(out, 's-sketcher.png')});

  const tree = await page.evaluate(() => {
    const {doc, T} = window.__v5, host = document.querySelector('#v5-check'), applied = [];
    host.replaceChildren();
    // an injected stub of Studio's delete (removes the feature and its sketch), to drive the tree's own button
    const ops = {deleteFeature: (d, id) => ({...d, commands: d.commands.filter(c => c.id !== id && c.id !== d.commands.find(x => x.id === id).sketch)})};
    const readOnly = document.createElement('div');
    T.mountFeatureTree(readOnly, doc, null, {word: en => en, apply: () => applied.push('read-only'), openSketch: () => {}});
    const disabled = readOnly.querySelector('[aria-label="Delete extrude2"]').disabled;
    T.mountFeatureTree(host, doc, null, {word: en => en, apply: (next, label) => applied.push({next, label}), ops, openSketch: () => {}});
    const rows = [...host.querySelectorAll('#cad-feature-tree > ol > li')].map(li => [li.dataset.kind, li.dataset.command, li.querySelector('ul button')?.dataset.sketch ?? null]);
    host.querySelector('[aria-label="Delete extrude2"]').click();
    return {rows, disabled, applied: applied.map(a => ({ids: a.next.commands.map(c => c.id), label: a.label}))};
  });
  check('T feature tree rows and delete', JSON.stringify(tree.rows) === JSON.stringify([['extrude', 'extrude2', 'sketch1'], ['sketch', 'sketch5', 'sketch5']])
    && tree.disabled && tree.applied.length === 1 && JSON.stringify(tree.applied[0].ids) === '["sketch5"]' && tree.applied[0].label.ko === 'extrude2 삭제', tree);

  // ---- P: the version 6 physics panels with stub operations ----
  await page.evaluate(() => document.querySelector('#v5-check')?.remove());
  const physics = await page.evaluate(async () => {
    const M = await import('/workspace-assets/workspace-cad-materials.mjs');
    const sk = (id, plane) => ({op: 'sketch', id, plane, points: [], lines: [], arcs: [], circles: [], constraints: []});
    const doc = {format: 'openphysics-cad', version: 6, name: 'Two-layer wall', unit: 'mm', next_id: 12,
      workplanes: [{id: 'wp5', on_face: 'body3/extrude2/sketch1/end', offset: 0}],
      commands: [sk('sketch1', 'XY'), {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false},
        sk('sketch4', 'wp5'), {op: 'extrude', id: 'extrude6', sketch: 'sketch4', body: 'body7', operation: 'new', depth: 3, flip: false}],
      materials: [{id: 'mat8', name: 'Steel', thermal_conductivity: 45}, {id: 'mat9', name: 'Insulation', thermal_conductivity: 0.04}],
      bodies: [{body: 'body3', material: 'mat8'}], interfaces: [],
      conditions: [{id: 'bc10', kind: 'fixed_temperature', kelvin: 400, faces: ['body3/extrude2/sketch1/start'], unresolved: []}]};
    const reply = {ok: true, bodies: [
      {id: 'body3', face_table: [{reference: 'body3/extrude2/sketch1/start', area_mm2: 600}, {reference: 'body3/extrude2/sketch1/end', area_mm2: 600, exposed_area_mm2: 0}]},
      {id: 'body7', face_table: [{reference: 'body7/extrude6/sketch4/start', area_mm2: 900, exposed_area_mm2: 300}]}],
      contacts: [{bodies: ['body3', 'body7'], tag: '~body3|body7', area_mm2: 600, faces: [['body3/extrude2/sketch1/end', 'body7/extrude6/sketch4/start']]}]};
    const values = {outward_w: {'body3/extrude2/sketch1/start': -1.2}, conditions_w: {bc10: -1.2},
      interfaces: {'~body3|body7': {w: 1.2, area_mm2: 600, state: 'bonded'}},
      bodies: {body3: {generated_w: 0, volume_mm3: 3000, minimum_k: 399.9, maximum_k: 400}}, balance_w: 0};
    const deeper = {...doc, commands: doc.commands.map(c => c.id === 'extrude2' ? {...c, depth: 6} : c)};
    const records = [{result: 'cad-steady-heat-v3', run: 'r1', document: doc, settings: {h_mm: 2}, values},
      {result: 'cad-steady-heat-v3', run: 'r0', document: deeper, settings: {h_mm: 2}, values}];
    const applied = [], notices = [];
    const inUse = () => { const e = new Error('in use'); e.code = 'CAD_FEATURE_IN_USE'; e.path = '/materials/0'; e.params = {material: 'mat8', dependents: ['body3']}; throw e; };
    const ops = {
      addMaterial: (d, m) => ({doc: {...d, materials: [...d.materials, {id: 'mat12', ...m}], next_id: 13}, id: 'mat12'}),
      renameMaterial: d => d, setMaterialConductivity: d => d, deleteMaterial: inUse,
      setBodySettings: (d, bodies, set) => ({...d, bodies: [...d.bodies, ...bodies.map(body => ({body, ...set}))]}),
      setInterfaceState: (d, a, b, state) => ({...d, interfaces: state === 'separated' ? [{bodies: [a, b], state}] : []}),
      applyCondition: d => { const e = new Error('overlap'); e.code = 'CAD_CONDITION_OVERLAP'; e.path = ''; e.params = {face: 'body3/extrude2/sketch1/start', condition: 'bc10', kind: 'fixed_temperature'}; throw e; },
      replaceCondition: (d, faces, kind, values) => ({...d, conditions: [...d.conditions.filter(x => !x.faces.some(f => faces.includes(f))), {id: 'bc12', kind, faces, unresolved: [], ...values}]}),
      cadOperationNotice: () => ({left: ['bc10']}),
      removeConditionFaces: d => d};
    const host = document.createElement('div'); host.id = 'v6-check';
    host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
    document.body.append(host);
    const selection = {faces: ['body3/extrude2/sketch1/end']};
    const mount = (r = reply) => { host.replaceChildren(); return M.mountPhysicsPanels(host, doc, r, {word: en => en, apply: (next, label) => applied.push({next, label}),
      ops, state: {}, records, settings: {h_mm: 2}, onNotice: n => notices.push(n), selection}); };
    mount();
    const note = () => host.querySelector('#cad-physics-note').textContent;
    host.querySelector('#cad-material-add input[type=text]').value = 'Copper';
    host.querySelector('#cad-material-add input[type=number]').value = '400';
    host.querySelector('#cad-material-add').requestSubmit();
    host.querySelector('[aria-label="Delete material mat8"]').click();
    const inUseText = note();
    host.querySelector('[aria-label="Select body7"]').click();
    const material = host.querySelector('#cad-body-settings select'); material.value = 'mat9';
    host.querySelector('#cad-body-settings').requestSubmit();
    const state = host.querySelector('#cad-interfaces select'); state.value = 'separated'; state.dispatchEvent(new Event('change'));
    const form = host.querySelector('#cad-condition-form');
    form.querySelector('[data-field=kelvin]').value = '350'; form.requestSubmit();
    const coveredText = note();
    selection.faces = ['body3/extrude2/sketch1/start'];
    const kind = form.querySelector('select'); kind.value = 'convection'; kind.dispatchEvent(new Event('change'));
    form.querySelector('[data-field=coefficient]').value = '10'; form.querySelector('[data-field=ambient_kelvin]').value = '300';
    form.requestSubmit();
    const overlapText = note();
    form.querySelector('input[type=checkbox]').click(); form.requestSubmit();
    const tables = [...host.querySelectorAll('#cad-results table')].map(t => t.rows.length - 1);
    const earlier = host.querySelector('#cad-earlier-runs')?.textContent ?? '';
    const covered = [...host.querySelectorAll('#cad-covered li')].map(l => l.dataset.cover);
    // the protocol 5 supplement: a pair whose contact the worker could not compute
    mount({...reply, bodies: reply.bodies.map(b => ({...b, face_table: b.face_table.map(({exposed_area_mm2, ...f}) => f)})),
      contacts: [{bodies: ['body3', 'body7'], tag: '~body3|body7', area_mm2: null, faces: []}]});
    const unknown = {contact: host.querySelector('#cad-interfaces li')?.dataset.contact, choosable: !!host.querySelector('#cad-interfaces select'),
      cover: [...host.querySelectorAll('#cad-covered li')].map(l => l.dataset.cover)};
    mount();
    return {labels: applied.map(a => a.label.en), koLabels: applied.map(a => a.label.ko), inUseText, coveredText, overlapText,
      replace: notices.filter(Boolean).map(n => n.en), tables, earlier, covered, unknown};
  });
  await page.screenshot({path: join(out, 'physics-panels.png')});
  check('P version 6 physics panels: one labelled edit each, refusals and Replace worded, contact unknown, results',
    JSON.stringify(physics.labels) === JSON.stringify(['Add material Copper', 'Set material of 1 body', 'Separate body3 and body7', 'Replace with convection on 1 face'])
    && physics.koLabels[3] === '면 1개에 대류 바꿔 적용'
    && /mat8 \(Steel\) is assigned to body3/.test(physics.inUseText) && /body3\/extrude2\/sketch1\/end is covered/.test(physics.coveredText)
    && /already has a fixed temperature condition, bc10/.test(physics.overlapText)
    && physics.replace.length === 1 && /from bc10 \(fixed temperature\)/.test(physics.replace[0])
    && JSON.stringify(physics.tables) === '[1,1,1,1]' && /^Run 2 · computed from an earlier model \(changed: geometry\)/.test(physics.earlier)
    && JSON.stringify(physics.covered) === '["covered","partly"]'
    && physics.unknown.contact === 'unknown' && physics.unknown.choosable && JSON.stringify(physics.unknown.cover) === '["unknown","unknown","unknown"]', physics);
  await page.evaluate(() => document.querySelector('#v6-check')?.remove());

  // ---- ML: the physmat picker of the materials panel, on the real route and Studio's operations ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const ml = await tab.evaluate(async () => {
      const M = await import('/workspace-assets/workspace-cad-materials.mjs');
      const P = await import('/workspace-assets/workspace-cad-physics.mjs');
      const {CAD_DOCUMENT_VERSION} = await import('/workspace-assets/workspace-cad-schema.mjs');
      const doc = {format: 'openphysics-cad', version: CAD_DOCUMENT_VERSION, name: 'Plate', unit: 'mm', next_id: 100, files: [], workplanes: [], commands: [],
        materials: [], bodies: [], interfaces: [], conditions: [], studies: []};
      const host = document.createElement('div'); host.id = 'ml-check';
      host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
      document.body.append(host);
      const applied = [], state = {};
      const wait = async (ok) => { for (let i = 0; i < 100 && !ok(); i++) await new Promise(r => setTimeout(r, 50)); };
      const mount = (word = en => en) => { host.replaceChildren(); M.mountPhysicsPanels(host, doc, null, {word, apply: (next, label) => applied.push({next, label}), ops: P, state, records: [], settings: {}}); };
      mount();
      const select = () => host.querySelector('#cad-material-library select');
      await wait(() => select()?.options.length > 1);
      const options = [...select().options].map(o => o.value).filter(Boolean);
      const leftOut = host.querySelector('.cad-library-left-out').textContent;
      select().value = 'physmat:SiO2'; select().dispatchEvent(new Event('change'));
      const form = host.querySelector('#cad-material-add');
      const filled = [form.querySelector('input[type=text]').value, form.querySelector('input[type=number]').value];
      const lines = [...host.querySelectorAll('#cad-material-library-values li')].map(l => l.textContent);
      const status = host.querySelector('.cad-library-status').textContent;
      form.requestSubmit();
      const added = applied[0]?.next.materials.at(-1);
      // aluminium's law at 600 K
      const t = host.querySelector('#cad-material-library input[type=number]'); t.value = '600'; t.dispatchEvent(new Event('change'));
      await wait(() => /at 600 K/.test(host.querySelector('#cad-material-library-values')?.textContent ?? '') || select().value === '');
      select().value = 'physmat:Al'; select().dispatchEvent(new Event('change'));
      await wait(() => /at 600 K/.test(host.querySelector('#cad-material-library-values').textContent));
      const al = {k: form.querySelector('input[type=number]').value, lines: [...host.querySelectorAll('#cad-material-library-values li')].map(l => l.textContent),
        status: host.querySelector('.cad-library-status').textContent};
      mount(en => en === 'From the library ' ? '라이브러리에서 ' : en);
      await wait(() => select()?.options.length > 1);
      const kept = {temperature: host.querySelector('#cad-material-library input[type=number]').value, chosen: select().value};
      return {options, leftOut, filled, lines, status, label: applied[0]?.label, added, al, kept};
    });
    await tab.screenshot({path: join(out, 'material-library.png')});
    await tab.close();
    check('ML physmat picker: values with source and temperature, missing ones named, one labelled add with the version\'s fields',
      JSON.stringify(ml.options.slice(0, 9)) === JSON.stringify(['physmat:SiO2', 'physmat:Si', 'physmat:Si3N4', 'physmat:GaAs', 'physmat:Al2O3', 'physmat:Au', 'physmat:Ag', 'physmat:Cu', 'physmat:Al'])
      && ml.options.includes('physmat:aluminum') && ml.options.includes('physmat:dry_air')
      && /standard_air/.test(ml.leftOut) && /no thermal conductivity/.test(ml.leftOut)
      && JSON.stringify(ml.filled) === '["SiO2","1.38"]'
      && ml.lines[0] === 'Thermal conductivity 1.38 W/(m·K), stated at 300 K · source: handbook value, 300 K'
      && ml.lines.some(l => l === "Young's modulus 72000000000 Pa, no temperature stated · source: handbook value")
      && ml.status === "Not in physmat, left unset: electrical conductivity. Type them in this material's row under Materials after Add material."
      && ml.label?.en === 'Add material SiO2'
      && JSON.stringify(ml.added) === JSON.stringify({id: ml.added?.id, name: 'SiO2', thermal_conductivity: 1.38, density: 2203, specific_heat: 740, young_modulus: 72e9, poisson_ratio: 0.17, thermal_expansion: 5.5e-7})
      && ml.al.k === '229.5193857788989' && /^Thermal conductivity 229\.519 W\/\(m·K\), at 600 K, from physmat's temperature law · source: J\. G\. Hust and A\. B\. Lankford/.test(ml.al.lines[0])
      && /^Not in physmat, left unset: specific heat, Young's modulus, Poisson's ratio, thermal expansion coefficient\. Type them in this material's row under Materials after Add material; a structural study needs Young's modulus and Poisson's ratio\./.test(ml.al.status)
      && ml.kept.temperature === '600' && ml.kept.chosen === 'physmat:Al', ml);
  }

  // ---- SB: the bodies a study map shows, on the server's two-body records ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const structure = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_separated_overlap;
    const joule = JSON.parse(await readFile(new URL('../../tests/simcase/cad_study_records.json', import.meta.url), 'utf8')).records.joule_insulating_bonded;
    const sb = await tab.evaluate(async ({structure, joule}) => {
      const SR = await import('/workspace-assets/workspace-cad-structure-results.mjs');
      const ST = await import('/workspace-assets/workspace-cad-study-results.mjs');
      const host = document.createElement('div'); host.id = 'sb-check';
      host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
      document.body.append(host);
      const pause = ms => new Promise(r => setTimeout(r, ms));
      const legendOf = box => box.querySelector('.cad-structure-legend, .cad-study-map-legend')?.textContent ?? null;
      const out = {};
      // stage 8 (item 9): a structural map is drawn in the centre Graphics view (#canvas) of the run that holds it
      const C = await import('/workspace-assets/workspace-cad-centre.mjs'), centre = document.getElementById('canvas');
      C.claimCentre({kind: 'structure', key: structure.run ?? 'run'});
      const sbox = document.createElement('div'); host.append(sbox);
      const sstate = {};
      SR.mountStructureResults(sbox, structure, sstate, {word: e => e}); await pause(800);
      out.ticks = [...centre.querySelectorAll('.cad-map-bodies input[data-body]')].map(i => [i.dataset.body, i.checked]);
      out.all = legendOf(centre);
      const tick = b => { const i = centre.querySelector(`.cad-map-bodies input[data-body="${b}"]`); i.click(); };
      tick('body7'); await pause(800);
      out.body3 = legendOf(centre); out.body3Canvas = !!centre.querySelector('.cad-structure-map canvas');
      tick('body3'); await pause(500);
      out.none = legendOf(centre); out.noneCanvas = !!centre.querySelector('.cad-structure-map canvas');
      tick('body3'); tick('body7'); await pause(800);
      out.back = legendOf(centre);
      // the Joule run: the potential with an insulating body (its nodes have none: NaN), of it alone, and its temperature
      // stage 8 (item 9): a study map is drawn in the centre Graphics view (#canvas), chosen in the run's box
      const jbox = document.createElement('div'); host.append(jbox);
      const jstate = {};
      const mountJoule = () => { jbox.replaceChildren(); ST.mountStudyResults(jbox, joule, jstate, {word: e => e, render: mountJoule, title: 'Run 1'}); };
      mountJoule();
      const pick = k => { const c = jbox.querySelector('select'); c.value = k; c.dispatchEvent(new Event('change')); };
      pick('potential'); await pause(800);
      out.jAll = legendOf(centre); out.jInBox = !!jbox.querySelector('canvas');
      centre.querySelector('.cad-map-bodies input[data-body="body3"]').click(); await pause(600);
      out.jInsulating = legendOf(centre);
      pick('temperature'); await pause(800);
      out.jTemperature = legendOf(centre); out.jCanvas = !!centre.querySelector('.cad-study-map canvas');
      return out;
    }, {structure, joule});
    await tab.screenshot({path: join(out, 'study-bodies.png')});
    await tab.close();
    check('SB study maps: a body choice for two bodies; one body shows its own surface and scale, none asks for one; an insulator\'s nodes without a potential are grey, not an error',
      JSON.stringify(sb.ticks) === '[["body3",true],["body7",true]]'
      && /^Blue [^·]+$/.test(sb.all ?? '') && sb.back === sb.all
      && /· colour scale over the surface of the bodies shown \(body3\); the whole run: /.test(sb.body3 ?? '') && sb.body3Canvas
      && sb.none === 'Choose at least one body to show.' && !sb.noneCanvas
      && sb.jAll === 'Blue 0 V — Red 0.1 V' && sb.jInsulating === 'Blue 0 V — Red 0.1 V · colour scale over the surface of the bodies shown (body7); the whole run: 0–0.1 V'
      && /^Blue .+ K — Red .+ K · colour scale over the surface of the bodies shown \(body7\); the whole run: .+ K$/.test(sb.jTemperature ?? '') && sb.jCanvas && !sb.jInBox, sb);
  }

  // ---- AM: what the conditions asked for and what the mesh gave them (section 16), on a cylinder of radius
  // 1 mm meshed at 2 mm: a flux on its round end, a convection on its side and a source in it come out smaller; a run
  // reopened from its session asks the server for the same table ----
  {
    const R = 1, H = 2;
    const doc = {format: 'openphysics-cad', version: 16, name: 'Cylinder', unit: 'mm', next_id: 50, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', arcs: [], points: [{id: 's-c', xy: [0, 0]}], lines: [], circles: [{id: 's-o', center: 's-c', r: R}],
        constraints: [{id: 's-at', kind: 'origin', point: 's-c'}, {id: 's-r', kind: 'radius', curve: 's-o', value: R}]},
        {op: 'extrude', id: 'extrude1', sketch: 'sketch1', body: 'body1', operation: 'new', depth: H, flip: false}],
      materials: [{id: 'mat1', name: 'M', thermal_conductivity: 100}], bodies: [{body: 'body1', material: 'mat1', heat_source_density: 1e8}],
      interfaces: [], conditions: [], studies: []};
    const am = {};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const table = await tab.evaluate(async d => (await (await fetch('/api/model3d/cad/replay', {method: 'POST', headers: {'content-type': 'application/json'}, body: JSON.stringify({doc: d})})).json()).bodies?.[0]?.face_table ?? [], doc);
    const plane = f => f.surface === 'plane', low = table.filter(f => plane(f) && Math.abs(f.centroid_mm[2]) < 1e-9), top = table.filter(f => plane(f) && Math.abs(f.centroid_mm[2] - H) < 1e-9);
    const side = table.filter(f => !low.includes(f) && !top.includes(f)), refs = l => l.map(f => f.reference);
    doc.conditions = [{id: 'bc1', kind: 'fixed_temperature', kelvin: 300, faces: refs(low), unresolved: []},
      {id: 'bc2', kind: 'heat_flux', flux: 1e5, faces: refs(top), unresolved: []},
      {id: 'bc3', kind: 'convection', coefficient: 50, ambient_kelvin: 280, faces: refs(side), unresolved: []}];
    await tab.setInputFiles('#session-file', {name: 'cylinder.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-heat-run', {timeout: 120000}).catch(() => {});
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {});
    await tab.waitForTimeout(800);
    await tab.click('#cad-heat-run').catch(() => {});
    await tab.waitForSelector('#cad-results .cad-amounts li', {timeout: 300000}).catch(() => {});
    const lines = () => tab.evaluate(() => [...document.querySelectorAll('#cad-results > .cad-amounts li')].map(li => [li.dataset.condition ?? li.dataset.body, li.textContent]));
    am.run = await lines();
    await tab.screenshot({path: join(out, 'condition-amounts.png')});
    // the session with its run, opened again: the record has no amounts, the server is asked
    const done = tab.waitForEvent('download', {timeout: 60000}).catch(() => null);
    await tab.click('#file-menu-button'); await tab.click('#menu-export'); await tab.click('#menu-export-session');
    const asked = await tab.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
    if (asked) await tab.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
    const d = await done;
    const session = d ? await readFile(await d.path(), 'utf8') : null;
    await tab.close();
    if (session) {
      const again = await browser.newPage({viewport: {width: 1440, height: 900}});
      again.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      again.on('pageerror', e => errors.push(String(e)));
      const posted = [];
      again.on('request', q => { if (q.url().endsWith('/api/model3d/cad/amounts')) posted.push(q.method()); });
      await again.goto(base + '/workspace?fresh=1&lang=ko'); await again.waitForTimeout(800);
      await again.setInputFiles('#session-file', {name: 'cylinder-runs.json', mimeType: 'application/json', buffer: Buffer.from(session)});
      await again.waitForSelector('#cad-results .cad-amounts li', {timeout: 120000}).catch(() => {});
      am.reopened = await again.evaluate(() => [...document.querySelectorAll('#cad-results > .cad-amounts li')].map(li => [li.dataset.condition ?? li.dataset.body, li.textContent]));
      am.posted = posted;
      await again.close();
    }
    const pct = t => { const m = t.match(/([\d.]+) (?:W|mm²) of the ([\d.]+) (?:W|mm²)/); return m ? Number(m[1]) / Number(m[2]) : null; };
    check('AM a flux on a round end, a convection on a round side and a source in a round body name what the mesh gave them; a reopened run asks the server, in Korean',
      JSON.stringify(am.run?.map(([k]) => k)) === '["bc2","bc3","body1"]'
      && /^bc2 \(heat flux\): [\d.]+ W of the 0\.314\d? W asked went in: round faces are meshed as polygons\. The difference is −\d+\.\d %; a smaller curve tolerance for the mesh makes it smaller\.$/.test(am.run[0][1]) && pct(am.run[0][1]) < 0.99
      && /^bc3 \(convection\): its faces are meshed with [\d.]+ mm² of the 12\.57 mm² they have/.test(am.run[1][1]) && pct(am.run[1][1]) < 0.99
      && /^body1 \(heat source\): [\d.]+ W of the 0\.6283 W asked is generated/.test(am.run[2][1])
      && JSON.stringify(am.reopened?.map(([k]) => k)) === '["bc2","bc3","body1"]' && /^bc2\(열유속\): 0\.314\d? W 중 [\d.]+ W가 들어감: 둥근 면이 다각형으로 메시됨\. 차이는 −\d+\.\d %이며, 메시의 곡선 허용 오차를 줄이면 줄어듭니다\.$/.test(am.reopened[0][1])
      && am.posted?.length === 1, am);
  }

  // ---- RN: Results says "No result of the current model yet." only when no run of the current model is listed ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const tension = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_tension;
    const rn = await tab.evaluate(async (record) => {
      const M = await import('/workspace-assets/workspace-cad-materials.mjs');
      const host = document.createElement('div'); document.body.append(host);
      const mount = doc => { host.replaceChildren(); M.mountPhysicsPanels(host, doc, null, {word: en => en, apply: () => {}, ops: null, state: {}, records: [record], settings: record.settings}); };
      mount(record.document);
      const current = {none: !!host.querySelector('#cad-results-none'), runs: host.querySelectorAll('#cad-results details[data-run]').length};
      // a changed model: the study run is an earlier model's, so the line comes back
      mount({...record.document, name: record.document.name, commands: record.document.commands.map(c => c.op === 'extrude' ? {...c, depth: (c.depth ?? 1) * 2} : c)});
      const changed = {none: host.querySelector('#cad-results-none')?.textContent ?? null};
      host.remove();
      return {current, changed};
    }, tension);
    await tab.close();
    check('RN Results says there is no result of the current model only when no run of it is listed',
      rn.current.none === false && rn.current.runs === 1 && rn.changed.none === 'No result of the current model yet.', rn);
  }

  // ---- MP: the clean-up form's proposed defeature sizes follow the mesh size typed (stage 8, the structural walk) ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#step-file', new URL('../../tests/simcase/data/cad_step/box_mm.step', import.meta.url).pathname);
    await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
    await tab.click('#cad-step-import').catch(() => {});
    await tab.waitForSelector('#cad-prep-editor', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
    // the size this case is written for: an import chooses one from the part's size
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {}); await tab.waitForTimeout(800);
    const read = () => tab.evaluate(() => ({holes: document.getElementById('cad-defeature-holes')?.value, fillets: document.getElementById('cad-defeature-fillets')?.value,
      hint: document.getElementById('cad-defeature-hint')?.textContent ?? ''}));
    const mp = {before: await read()};
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '20'); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab'); await tab.waitForTimeout(800);
    mp.after = await read();
    // a size the user typed is kept when the mesh size changes again
    await tab.fill('#cad-defeature-holes', '3'); await tab.dispatchEvent('#cad-defeature-holes', 'change');
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '40'); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab'); await tab.waitForTimeout(800);
    mp.edited = await read();
    await tab.close();
    check('MP the proposed defeature sizes and their hint follow the mesh size typed, until the user gives a size',
      mp.before.holes === '0.1' && /the mesh size 2 mm/.test(mp.before.hint)
      && mp.after.holes === '1' && mp.after.fillets === '1' && /^Proposed: 0\.05 × the mesh size 20 mm\./.test(mp.after.hint)
      && mp.edited.holes === '3' && /the mesh size 40 mm/.test(mp.edited.hint), mp);
  }

  // ---- MS: Messages says what an edit did and that a study run finished (stage 8, the structural walk) ----
  for (const lang of ['en', 'ko']) {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const bar = {format: 'openphysics-cad', version: 10, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Bar', thermal_conductivity: 10, density: 2000, specific_heat: 500, electrical_conductivity: 100000}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'potential', volts: 0.1, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'potential', volts: 0, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study93', name: 'Warm-up', kind: 'joule', initial_kelvin: 300, time: {end_s: 4, steps: 4}}]};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    const status = () => tab.evaluate(() => document.getElementById('file-status')?.textContent ?? '');
    const ms = {lang, opened};
    // an edit: a study added in the panel
    await tab.selectOption('#cad-study-new-kind', 'electric'); await tab.click('#cad-study-add');
    await tab.waitForFunction(() => document.querySelectorAll('#cad-study-list button').length === 2, null, {timeout: 60000}).catch(() => {});
    await tab.waitForTimeout(500);
    ms.edit = await status();
    // a study run
    await tab.click('#cad-study-list button[data-study="study93"]').catch(() => {}); await tab.waitForTimeout(500);
    await tab.click('#cad-study-run-button').catch(() => {});
    await tab.waitForFunction(() => document.querySelectorAll('#cad-results details').length >= 1, null, {timeout: 90000}).catch(() => {});
    await tab.waitForTimeout(500);
    ms.run = await status();
    ms.line = await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? '');
    // Export › Model with runs suggests a name after the model (a save picker stubbed to read it, or the name dialog)
    await tab.evaluate(() => { window.showSaveFilePicker = async o => { window.__suggested = o?.suggestedName ?? null; throw new DOMException('stub', 'AbortError'); };
      document.getElementById('menu-export-session').click(); });
    await tab.waitForTimeout(800);
    ms.suggested = await tab.evaluate(() => window.__suggested ?? document.getElementById('save-name-input')?.value ?? null);
    await tab.close();
    check(`MS (${lang}) Messages says what an edit did and that a study run finished, the run's own line says so, and the session file is named after the model`,
      opened && (lang === 'en'
        ? /^Add study.*: done\.$/.test(ms.edit) && ms.run === 'Warm-up finished: Run 1 of this model. It is listed in Results.' && ms.line === ms.run
        : /: 적용했습니다\.$/.test(ms.edit) && ms.run === 'Warm-up 실행을 마쳤습니다: 이 모델의 결과 1. 결과에 나옵니다.' && ms.line === ms.run)
      && /^bar-session-\d{4}-\d{2}-\d{2}-\d{4}\.json$/.test(ms.suggested ?? ''), ms);
  }

  // ---- FK: an imported face's words say its surface's kind (stage 8, the structural walk) ----
  for (const lang of ['en', 'ko']) {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
    await tab.setInputFiles('#step-file', new URL('../../tests/simcase/data/cad_step/box_mm.step', import.meta.url).pathname);
    await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
    await tab.click('#cad-step-import').catch(() => {});
    await tab.waitForSelector('#cad-face-list button[data-face]', {timeout: 120000}).catch(() => {});
    const fk = await tab.evaluate(() => [...document.querySelectorAll('#cad-face-list button[data-face]')].map(b => [b.dataset.face, b.textContent]));
    await tab.close();
    const kind = lang === 'en' ? / · plane at [xyz] = −?[\d.]+ mm$/ : / · 평면 [xyz] = −?[\d.]+ mm$/, word = lang === 'en' ? /^Face \d+ · / : /^면 \d+ · /;
    check(`FK (${lang}) a box's imported faces are named by their entity number and "plane" with where it lies ("plane at x = 10 mm"); their references keep their form`,
      fk.length === 6 && fk.every(([ref, text]) => /^body\d+\/import\d+\/face\/\d+$/.test(ref) && word.test(text) && kind.test(text)), fk);
  }

  // ---- RC: a result in the centre view: its header, Show model and colour bar; another shape said first (stage 8, item 9) ----
  for (const lang of ['en', 'ko']) {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const bar = {format: 'openphysics-cad', version: 10, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Bar', thermal_conductivity: 10, density: 2000, specific_heat: 500}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'fixed_temperature', kelvin: 400, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}], studies: []};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    await tab.waitForSelector('#cad-heat-run:not([disabled])', {timeout: 60000}).catch(() => {});
    await tab.click('#cad-heat-run').catch(() => {});
    await tab.waitForSelector('[data-cad-heat-result]', {timeout: 120000}).catch(() => {});
    await tab.waitForTimeout(800);
    const read = () => tab.evaluate(() => {
      const c = document.getElementById('canvas'), barEl = document.getElementById('cad-result-colourbar');
      return {first: c.firstElementChild?.id ?? null, title: document.getElementById('cad-result-title')?.textContent ?? null,
        stale: document.getElementById('cad-result-stale')?.textContent ?? null, headFirst: document.getElementById('cad-result-head')?.firstElementChild?.id ?? null,
        bar: barEl ? [barEl.dataset.lo, barEl.dataset.hi, barEl.dataset.unit, barEl.getAttribute('aria-label')] : null,
        legend: document.getElementById('cad-temperature-legend')?.textContent ?? null, canvas: !!c.querySelector('#cad-temperature-canvas'),
        width: c.querySelector('#cad-temperature-canvas')?.getBoundingClientRect().width ?? 0, view: c.getBoundingClientRect().width};
    });
    const rc = {lang, shown: await read()};
    // the depth edited: the run is now of an earlier shape, which the header says first
    await tab.fill('form.cad-feature-params[data-feature="extrude2"] input[type=number] >> nth=0', '6').catch(() => {});
    await tab.press('form.cad-feature-params[data-feature="extrude2"] input[type=number] >> nth=0', 'Enter').catch(() => {});
    await tab.waitForFunction(() => /6 mm/.test(document.getElementById('cad-feature-tree')?.textContent ?? ''), null, {timeout: 60000}).catch(() => {});
    await tab.waitForTimeout(800);
    rc.afterEdit = await read();
    // the earlier run shown again: drawn, with the other shape said first
    await tab.click('[data-cad-heat-result="0"] button >> nth=0').catch(() => {});
    await tab.waitForFunction(() => !!document.getElementById('cad-result-stale'), null, {timeout: 60000}).catch(() => {});
    rc.stale = await read();
    await tab.click('#cad-result-model').catch(() => {}); await tab.waitForTimeout(800);
    rc.model = await read();
    await tab.close();
    const en = lang === 'en';
    check(`RC (${lang}) a result in the centre view: a header with Show model and a colour bar over the view's width; another shape is said first`,
      rc.shown.first === 'cad-result-head' && rc.shown.stale === null && rc.shown.canvas && rc.shown.width > 720
      && rc.shown.title === (en ? 'Temperature field · Run 1 · 5 mm' : '온도장 · 결과 1 · 5 mm')
      && rc.shown.bar?.[0] === '300' && rc.shown.bar?.[1] === '400' && rc.shown.bar?.[2] === 'K'
      && /colour scale over the whole run|색 범위: 실행 전체/.test(rc.shown.legend ?? '')
      && rc.stale.headFirst === 'cad-result-stale' && (en ? /^This result was computed on an earlier shape of the model\./ : /^이 결과는 모델의 이전 형상에서 계산했습니다\./).test(rc.stale.stale ?? '')
      && !rc.afterEdit.canvas && rc.stale.canvas && !rc.model.canvas && rc.model.title === null, rc);
  }

  // ---- CC: stage 7c contact rows, the warning before a run and Replace of a STEP file ----
  const contacts = await page.evaluate(async () => {
    const C = await import('/workspace-assets/workspace-cad-contacts.mjs');
    const I = await import('/workspace-assets/workspace-cad-import.mjs');
    const s = C.createCadContactSession();
    const doc = {format: 'openphysics-cad', version: 13, kind: 'assembly', name: 'Wall', unit: 'mm', next_id: 30,
      parts: [{id: 'partdef1', name: 'Slab', next_id: 9, files: [{id: 'file2', name: 'slab.step', sha256: '0'.repeat(64), bytes: 10, text: 'ISO-10303'}], workplanes: [], commands: []}],
      instances: [{id: 'inst4', part: 'partdef1'}, {id: 'inst5', part: 'partdef1'}], constraints: [], materials: [], bodies: [],
      interfaces: [{bodies: ['inst4:body3', 'inst5:body3'], state: 'separated'}], conditions: [], studies: []};
    s.afterMatch([
      {before: null, after: '~inst3:body3|inst4:body3', status: 'appeared', state: 'bonded', area_before_mm2: null, area_after_mm2: 50},
      {before: '~inst4:body3|inst5:body3', after: '~inst4:body3|inst5:body3', status: 'ambiguous', state: 'separated', area_before_mm2: 100, area_after_mm2: 100}], doc);
    const host = document.createElement('div'); host.id = 'v7c-check';
    host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
    document.body.append(host);
    const applied = window.__v7cApplied = [];
    const setState = (d, a, b, state) => ({...d, interfaces: state === 'separated' ? [{bodies: [a, b], state}] : []});
    C.mountContactRows(host, doc, {word: en => en, apply: (next, label, options) => applied.push({next, label, options}), setState, session: s});
    const rows = [...host.querySelectorAll('#cad-contact-rows li')].map(li => [li.dataset.contact, li.dataset.status, li.dataset.flagged]);
    const warning = C.cadContactWarningText(C.cadContactWarning(s.flags())).en;
    host.querySelector('[data-contact-bonded]').click();
    const afterChoice = {flags: s.flags(), label: applied[0]?.label?.en, interfaces: applied[0]?.next?.interfaces};
    // Replace… on a kept STEP file: the chosen file goes to replaceCadFile, applied with its contacts matched
    // an assembly replaces a part definition's file through the part edit (section 1.4: replaceCadPartFile)
    const ops = {replaceCadPartFile: (d, part, file, entry) => ({...d, edited: {part, file, name: entry.name, text: entry.text}})};
    // both texts are listed first (section 1.4); the stub lists one and the same solid
    const request = async () => ({ok: true, solids: [{item: 1, occurrence: [], names: ['Slab'], faces: 6, measure: {volume: 1, centroid: [0, 0, 0]}}]});
    I.mountStepFiles(host, doc, {word: en => en, apply: (next, label, options) => applied.push({next, label, options}), ops, request, refusal: e => ({en: e.message, ko: e.message})});
    return {rows, warning, afterChoice, files: [...host.querySelectorAll('#cad-step-files li')].map(li => li.dataset.file)};
  });
  await page.setInputFiles('#v7c-check input[data-replace-file="partdef1/file2"]', {name: 'slab2.step', mimeType: 'application/step', buffer: Buffer.from('ISO-10303-21;\nEND-ISO-10303-21;\n')});
  await page.waitForFunction(() => window.__v7cApplied.length === 2, null, {timeout: 10000}).catch(() => {});
  const replaced = await page.evaluate(() => {
    const last = window.__v7cApplied[1];
    return last ? {replaced: last.next.edited, label: last.label.en, scope: [...(last.options?.contacts?.scope ?? [])]} : null;
  });
  await page.screenshot({path: join(out, 'contact-rows.png')});
  check('CC stage 7c: flagged rows first with their choices, the warning names the state, Make bonded confirms, Replace… a STEP file',
    JSON.stringify(contacts.rows) === JSON.stringify([['~inst4:body3|inst5:body3', 'ambiguous', 'true'], ['~inst3:body3|inst4:body3', 'appeared', 'false']])
    && /~inst4:body3\|inst5:body3 ambiguous → separated/.test(contacts.warning)
    && contacts.afterChoice.flags.length === 0 && contacts.afterChoice.label === 'Make ~inst4:body3|inst5:body3 bonded'
    && JSON.stringify(contacts.afterChoice.interfaces) === '[]'
    && JSON.stringify(contacts.files) === '["partdef1/file2"]'
    && replaced?.replaced?.part === 'partdef1' && replaced.replaced.file === 'file2' && replaced.replaced.name === 'slab2.step'
    && replaced.replaced.text === 'ISO-10303-21;\nEND-ISO-10303-21;\n' && replaced.label === 'Replace slab.step by slab2.step'
    && JSON.stringify(replaced.scope) === '["inst4","inst5"]', {...contacts, replaced});
  await page.evaluate(() => document.querySelector('#v7c-check')?.remove());

  // ---- R: a real version 6 run and its Results ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const rect = (id, x, w, p) => { const n = ['a', 'b', 'c', 'd'].map(s => p + s), xy = [[x, 0], [x + w, 0], [x + w, 10], [x, 10]];
      const l = [[p + '1', n[0], n[1]], [p + '2', n[1], n[2]], [p + '3', n[2], n[3]], [p + '4', n[3], n[0]]];
      return {op: 'sketch', id, plane: 'XY', points: n.map((id, i) => ({id, xy: xy[i].map(v => v + 0.1)})), lines: l.map(([id, start, end]) => ({id, start, end})), arcs: [], circles: [],
        constraints: [k(p + 'x', 'coordinate', {point: n[0], axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: n[0], axis: 'y', value: 0}),
          k(p + 'h1', 'horizontal', {line: l[0][0]}), k(p + 'v1', 'vertical', {line: l[1][0]}), k(p + 'h2', 'horizontal', {line: l[2][0]}), k(p + 'v2', 'vertical', {line: l[3][0]}),
          k(p + 'w', 'length', {line: l[0][0], value: w}), k(p + 'h', 'length', {line: l[1][0], value: 10})]}; };
    const extrude = (id, sketch, body) => ({op: 'extrude', id, sketch, body, operation: 'new', depth: 5, flip: false});
    const wall = {format: 'openphysics-cad', version: 6, name: 'Two boxes', unit: 'mm', next_id: 100, workplanes: [],
      commands: [rect('sketch1', 0, 20, 'a'), extrude('extrude2', 'sketch1', 'body3'), rect('sketch4', 20, 10, 'b'), extrude('extrude5', 'sketch4', 'body6')],
      materials: [{id: 'mat8', name: 'Steel', thermal_conductivity: 10}], bodies: [{body: 'body3', material: 'mat8'}, {body: 'body6', material: 'mat8'}], interfaces: [],
      conditions: [{id: 'bc9', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []},
        {id: 'bc10', kind: 'fixed_temperature', kelvin: 320, faces: ['body6/extrude5/sketch4/side/b2'], unresolved: []}]};
    await page.setInputFiles('#session-file', {name: 'two-boxes.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: wall}))});
    // the earlier scenes edited this page's model: Studio asks before opening a file over it, and opening without saving answers it
    const asked = await page.waitForSelector('#leave-confirm[open]', {timeout: 15000}).then(() => true, () => false);
    if (asked) await page.locator('#leave-confirm[open] #leave-go').click();
    // wait for this file's own model (its two boxes' contact), not only the physics panel the earlier model also had
    await page.waitForFunction(() => /body3 · body6/.test(document.querySelector('#cad-interfaces li')?.textContent ?? ''), null, {timeout: 30000}).catch(() => {});
    check('R a file opened over an edited model asks first, and opening without saving opens it', asked
      && await page.evaluate(() => /two-boxes\.json/.test(document.querySelector('#file-status')?.textContent ?? '')),
      await page.evaluate(() => ({status: document.querySelector('#file-status')?.textContent ?? '', pair: document.querySelector('#cad-interfaces li')?.textContent ?? ''})));
    await page.click('#cad-heat-run');
    await page.waitForSelector('#cad-results table', {timeout: 240000}).catch(() => {});
    const rows = await page.evaluate(() => [...document.querySelectorAll('#cad-results table')].map(t => [...t.rows].slice(1).map(r => [r.dataset.face ?? null, ...[...r.cells].map(c => c.textContent)])));
    const pair = await page.evaluate(() => document.querySelector('#cad-interfaces li')?.textContent ?? '');
    await page.screenshot({path: join(out, 'r-results.png')});
    await page.selectOption('#cad-interfaces select', 'separated');
    await page.waitForSelector('#cad-earlier-runs', {timeout: 20000}).catch(() => {});
    const earlier = await page.evaluate(() => document.querySelector('#cad-earlier-runs')?.textContent ?? '');
    const face = f => rows[0]?.find(r => r[0] === f)?.slice(1), cond = c => rows[1]?.find(r => r[1] === c)?.slice(1);
    const real = {pair, a4: face('body3/extrude2/sketch1/side/a4'), b2: face('body6/extrude5/sketch4/side/b2'), bc9: cond('bc9'), bc10: cond('bc10'),
      interface: rows[2]?.[0]?.slice(1), bodies: rows[3]?.map(r => r.slice(1)), earlier};
    check('R a real version 6 run: 1/3 W through two bonded boxes, 313.333 K at the contact, then an earlier run',
      /50 mm²/.test(pair) && real.a4?.[2] === '0.333333 W' && real.b2?.[2] === '-0.333333 W' && real.bc9?.[3] === '0.333333 W' && real.bc10?.[3] === '-0.333333 W'
      && JSON.stringify(real.interface) === JSON.stringify(['body3 → body6', 'bonded', '-0.333333 W', '50 mm²', '-6666.67 W/m²'])
      && real.bodies?.[0]?.[3] === '300–313.333 K' && real.bodies?.[1]?.[3] === '313.333–320 K'
      && /^Run 1 · computed from an earlier model \(changed: physics\)/.test(earlier), real);
  }

  // ---- V: version 7: STEP export and import, edge picking and a fillet ----
  {
    const facts = page2 => page2.evaluate(() => ({measure: document.querySelector('#cad-measure')?.textContent ?? '',
      tree: [...document.querySelectorAll('#cad-feature-tree > ol > li > span')].map(s => s.textContent),
      undo: [...document.querySelectorAll('button')].map(b => b.title || '').find(t => /^Undo/.test(t)) ?? '',
      messages: document.querySelector('#mp-messages')?.textContent ?? ''}));
    const volume = text => Number((/Volume ([\d,.]+)/.exec(text)?.[1] ?? 'NaN').replace(/,/g, ''));
    await page.click('#file-menu-button'); await page.click('#menu-export');
    const [download] = await Promise.all([page.waitForEvent('download', {timeout: 60000}), page.click('#menu-export-step')]);
    const stepPath = join(out, download.suggestedFilename()); await download.saveAs(stepPath);   // the model's name, imported back
    const stepText = await readFile(stepPath, 'utf8');
    const exported = {name: download.suggestedFilename(), solids: (stepText.match(/=MANIFOLD_SOLID_BREP\(/g) || []).length};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});   // a fresh tab of its own
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    await tab.setInputFiles('#step-file', {name: 'control.step', mimeType: 'application/step', buffer: Buffer.from('ISO-10303-21;\u001bHEADER;')});
    await tab.waitForTimeout(500);
    const control = {dialog: !!(await tab.$('#cad-step-dialog')), words: await tab.evaluate(() => document.body.textContent.includes('This file cannot be added'))};
    await tab.setInputFiles('#step-file', stepPath);
    await tab.waitForSelector('#cad-step-dialog', {timeout: 60000});
    const listed = await tab.evaluate(() => [...document.querySelectorAll('#cad-step-solids tr[data-solid]')].map(r => r.cells[6].textContent));
    for (const box of await tab.$$('#cad-step-solids input[type=checkbox]:not([disabled])')) await box.check();
    await tab.click('#cad-step-import');
    // without a worker that builds imports there is no solid: V fails and the checks after it still run
    const built = await tab.waitForSelector('#cad-canvas', {timeout: 60000}).then(() => true).catch(() => false); await tab.waitForTimeout(2000);
    const imported = {...await facts(tab), name: await tab.evaluate(() => document.querySelector('#breadcrumb')?.textContent), built};
    // pick an edge: click across the view until one is picked
    let pair = null, filleted = {measure: '', tree: [], undo: '', messages: ''};
    if (built) {
    await tab.selectOption('#cad-edge-kind', 'fillet'); await tab.click('#cad-edge-pick');
    const view = await (await tab.$('#cad-canvas')).boundingBox();
    for (let fy = 0.25; fy <= 0.75 && !pair; fy += 0.025) for (let fx = 0.25; fx <= 0.75 && !pair; fx += 0.025) {
      await tab.mouse.click(view.x + view.width * fx, view.y + view.height * fy); await tab.waitForTimeout(20);
      pair = await tab.evaluate(() => document.querySelector('#cad-edge-picked li')?.dataset.pair ?? null);
    }
    await tab.screenshot({path: join(out, 'v-edge.png')});
    await tab.fill('#cad-edge-size', '1'); await tab.click('#cad-edge-add'); await tab.waitForTimeout(5000);
    filleted = await facts(tab);
    }
    const removed = volume(imported.measure) - volume(filleted.measure), round = 1 - Math.PI / 4;
    const length = [5, 10, 20].find(L => Math.abs(removed - round * L) < 1e-6);
    await tab.close();
    check('V version 7: STEP export and import, edge picking and a 1 mm fillet',
      exported.name === 'Two boxes.step' && exported.solids === 2 && !control.dialog && control.words
      && JSON.stringify(listed) === JSON.stringify(['20 × 10 × 5', '10 × 10 × 5']) && imported.name === 'Two boxes'
      && /Faces 12 · Volume 1,500 mm³/.test(imported.measure) && imported.tree.length === 2 && /^import\d+ · body\d+ “body3” from Two boxes\.step/.test(imported.tree[0])
      && !!pair && /^body\d+\/import\d+\/face\/\d+\|body\d+\/import\d+\/face\/\d+$/.test(pair) && length !== undefined
      && /^fillet\d+ · round body\d+ · r 1 mm · 1 edge$/.test(filleted.tree.at(-1)) && filleted.undo === 'Undo: Add fillet',
      {exported, control, listed, imported, pair, filleted, removed, length});
  }

  // ---- X: version 8 shells, patterns and drafts on the real worker ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const sketch = {op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
      lines: [{id: 'l1', start: 'a', end: 'b'}, {id: 'l2', start: 'b', end: 'c'}, {id: 'l3', start: 'c', end: 'd'}, {id: 'l4', start: 'd', end: 'a'}], arcs: [], circles: [],
      constraints: [k('k1', 'coordinate', {point: 'a', axis: 'x', value: 0}), k('k2', 'coordinate', {point: 'a', axis: 'y', value: 0}), k('k3', 'horizontal', {line: 'l1'}),
        k('k4', 'vertical', {line: 'l2'}), k('k5', 'horizontal', {line: 'l3'}), k('k6', 'vertical', {line: 'l4'}), k('k7', 'length', {line: 'l1', value: 20}), k('k8', 'length', {line: 'l2', value: 10})]};
    const box = {format: 'openphysics-cad', version: 8, name: 'Box', unit: 'mm', next_id: 20, files: [], workplanes: [],
      commands: [sketch, {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [], bodies: [], interfaces: [], conditions: []};
    const asked = [];   // whether Studio asked before each open: a file opened over an edited model asks, and opening without saving answers it
    const open = async (doc, overEdit = false) => {
      await tab.setInputFiles('#session-file', {name: 'v8.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      const ask = overEdit && await tab.waitForSelector('#leave-confirm[open]', {timeout: 15000}).then(() => true, () => false);
      if (ask) await tab.locator('#leave-confirm[open] #leave-go').click();
      if (overEdit) asked.push(ask);
      // wait for this file's own model (its name), not only the editor the earlier model also had
      await tab.waitForFunction(name => document.querySelector('#breadcrumb')?.textContent === name, doc.name, {timeout: 30000}).catch(() => {});
      return tab.waitForSelector('#cad-shape-editor', {timeout: 30000}).then(() => true).catch(() => false);
    };
    const state = () => tab.evaluate(() => ({measure: document.querySelector('#cad-measure')?.textContent ?? '', bar: document.querySelector('#cad-preview-bar')?.dataset.state ?? null,
      faces: [...document.querySelectorAll('#cad-face-list button')].map(b => b.dataset.face), note: document.querySelector('#cad-shape-note')?.textContent ?? '',
      messages: document.querySelector('#mp-messages')?.textContent ?? '',
      tree: [...document.querySelectorAll('#cad-feature-tree > ol > li > span')].map(s => s.textContent),
      undo: [...document.querySelectorAll('button')].map(b => b.title || '').find(t => /^Undo/.test(t)) ?? ''}));
    const settle = async (test, ms = 30000) => { const until = Date.now() + ms; let st;
      do { await tab.waitForTimeout(200); st = await state(); } while (!test(st) && Date.now() < until); return st; };
    const volume = text => Number((/Volume ([\d,.]+)/.exec(text)?.[1] ?? 'NaN').replace(/,/g, ''));
    const near = (a, b) => Math.abs(a - b) < 1e-6 * Math.max(1, Math.abs(b));
    const set = async (sel, value) => { await tab.fill(sel, String(value)); await tab.dispatchEvent(sel, 'change'); };
    const result = {};
    // shell
    result.opened = await open(box);
    await tab.click('[data-face="body3/extrude2/sketch1/end"]');
    await tab.selectOption('#cad-shape-kind', 'shell'); await set('#cad-shell-thickness', 1);
    await tab.click('#cad-shape-preview');
    result.shellPreview = await settle(st => st.bar === 'shown' || st.bar === 'refused');
    await tab.screenshot({path: join(out, 'x-shell-preview.png')});
    await tab.click('#cad-preview-apply').catch(() => {});
    result.shell = await settle(st => /^Faces/.test(st.measure) && st.undo === 'Undo: Add shell');
    // pattern
    const cut = [{op: 'sketch', id: 'sketch4', plane: 'XY', points: [{id: 'p', xy: [3, 5]}], lines: [], arcs: [], circles: [{id: 'pin', center: 'p', r: 1}],
      constraints: [k('k9', 'coordinate', {point: 'p', axis: 'x', value: 3}), k('k10', 'coordinate', {point: 'p', axis: 'y', value: 5}), k('k11', 'radius', {curve: 'pin', value: 1})]},
      {op: 'extrude', id: 'extrude5', sketch: 'sketch4', body: 'body3', operation: 'cut', depth: 5, flip: false}];
    await open({...box, name: 'Plate', commands: [...box.commands, ...cut]}, true);
    await settle(st => /Volume/.test(st.measure));
    await tab.selectOption('#cad-shape-kind', 'pattern'); await tab.check('#cad-pattern-feature-extrude5');
    await set('#cad-pattern-spacing', 5); await set('#cad-pattern-count', 3);
    await tab.click('#cad-shape-preview');
    result.patternPreview = await settle(st => st.bar === 'shown' || st.bar === 'refused');
    await tab.screenshot({path: join(out, 'x-pattern-preview.png')});
    await tab.click('#cad-preview-apply').catch(() => {});
    result.pattern = await settle(st => !/^Preview/.test(st.measure) && st.undo === 'Undo: Add pattern');
    // draft about XY, then about a workplane on the start face added with the draft
    await open({...box, name: 'Block'}, true);
    await settle(st => /Volume/.test(st.measure));
    await tab.click('[data-face="body3/extrude2/sketch1/side/l2"]');
    await tab.selectOption('#cad-shape-kind', 'draft'); await set('#cad-draft-angle', 5); await tab.selectOption('#cad-draft-neutral', 'XY');
    await tab.click('#cad-shape-add');
    result.draftXY = await settle(st => st.undo === 'Undo: Add draft');
    await tab.click('button[title^="Undo"]');
    result.undoneXY = await settle(st => volume(st.measure) === 1000);
    await tab.click('[data-face="body3/extrude2/sketch1/start"]'); await tab.click('#cad-draft-neutral-face');
    await tab.click('[data-face="body3/extrude2/sketch1/side/l2"]');
    await tab.click('#cad-shape-preview');
    result.draftPreview = await settle(st => st.bar === 'shown' || st.bar === 'refused');
    await tab.click('#cad-preview-apply').catch(() => {});
    result.draftFace = await settle(st => !/^Preview/.test(st.measure) && st.undo === 'Undo: Add draft');
    await tab.click('button[title^="Undo"]');
    result.undoneFace = await settle(st => volume(st.measure) === 1000);
    await tab.close();
    check('X files opened over the edited shell and pattern ask first, and opening without saving opens them', asked.length === 2 && asked.every(Boolean), asked);
    const wedge = 0.5 * 25 * Math.tan(5 * Math.PI / 180) * 10;
    const r = result, inner = r.shell.faces.filter(f => /^body3\/shell\d+\/inner\//.test(f)).length;
    const copies = r.pattern.faces.filter(f => /^body3\/pattern\d+\/[12]\/extrude5\/sketch4\/side\/pin$/.test(f)).length;
    check('X version 8: shell, pattern and draft previewed, then applied as one entry each, on the real worker',
      r.opened && r.shellPreview.bar === 'shown' && /^Preview: Faces 11 · Volume 424 mm³/.test(r.shellPreview.measure) && r.shellPreview.undo !== 'Undo: Add shell'
      && near(volume(r.shell.measure), 424) && inner === 5 && /^shell\d+ · shell body3 · wall 1 mm · 1 open face$/.test(r.shell.tree.at(-1))
      && r.patternPreview.bar === 'shown' && near(volume(r.patternPreview.measure), 1000 - 15 * Math.PI)
      && near(volume(r.pattern.measure), 1000 - 15 * Math.PI) && copies === 2 && /^pattern\d+ · 3 × extrude5 along XY x · 5 mm$/.test(r.pattern.tree.at(-1))
      && Math.abs(volume(r.draftXY.measure) - (1000 - wedge)) < 1e-6 && Math.abs(volume(r.draftFace.measure) - (1000 + wedge)) < 1e-6
      && r.draftPreview.bar === 'shown' && /^draft\d+ · draft 1 face of body3 · 5° from wp\d+$/.test(r.draftFace.tree.at(-1))
      && volume(r.undoneXY.measure) === 1000 && volume(r.undoneFace.measure) === 1000 && r.undoneFace.tree.length === 1,
      {...result, expected: {shell: 424, pattern: 1000 - 15 * Math.PI, draftXY: 1000 - wedge, draftFace: 1000 + wedge}, inner, copies});
  }

  // ---- Y: version 10 studies on the stage 6a server ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const bar = {format: 'openphysics-cad', version: 10, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Bar', thermal_conductivity: 10, density: 2000, specific_heat: 500, electrical_conductivity: 100000}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'potential', volts: 0.1, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'potential', volts: 0, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study93', name: 'Warm-up', kind: 'joule', initial_kelvin: 300, time: {end_s: 4, steps: 4}},
        {id: 'study94', name: 'Long', kind: 'transient_heat', initial_kelvin: 300, time: {end_s: 1000, steps: 10000, save_every: 100}}]};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    const lastRun = () => tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details')].at(-1); if (!d) return null;
      const s = d.querySelector('input[type=range]'); if (s) { s.value = s.max; s.dispatchEvent(new Event('input')); }
      return {count: document.querySelectorAll('#cad-results details').length, summary: d.querySelector('summary').textContent, resistance: d.querySelector('.cad-resistance')?.textContent ?? '',
        label: d.querySelector('.cad-study-time-label')?.textContent ?? '', cells: [...d.querySelectorAll('td')].map(x => x.textContent),
        maps: [...d.querySelectorAll('select option')].map(o => o.value)}; });
    const runAndWait = async (count) => {
      const seen = new Set();
      await tab.click('#cad-study-run-button');
      for (let i = 0; i < 360; i++) {
        await tab.waitForTimeout(250);
        const s = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''); if (s) seen.add(s);
        if ((await tab.evaluate(() => document.querySelectorAll('#cad-results details').length)) >= count) break;
      }
      return [...seen];
    };
    const result = {opened};
    // the Joule study
    await tab.click('#cad-study-list button[data-study="study93"]').catch(() => {});
    result.progress = await runAndWait(1);
    result.joule = await lastRun();
    await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details')].at(-1); const sel = [...d.querySelectorAll('select')].at(-1); sel.value = 'potential'; sel.dispatchEvent(new Event('change')); });
    await tab.waitForTimeout(1500);
    result.map = await tab.evaluate(() => ({canvas: !!document.querySelector('canvas.cad-study-map-canvas'), legend: document.querySelector('.cad-study-map-legend')?.textContent ?? ''}));
    // an electric study added in the panel
    await tab.selectOption('#cad-study-new-kind', 'electric'); await tab.click('#cad-study-add');
    await tab.waitForTimeout(3000);
    result.added = await tab.evaluate(() => ({list: [...document.querySelectorAll('#cad-study-list button')].map(b => b.textContent),
      undo: [...document.querySelectorAll('button')].map(b => b.title || '').find(t => /^Undo/.test(t)) ?? ''}));
    const added = await tab.evaluate(() => [...document.querySelectorAll('#cad-study-list button')].at(-1)?.dataset.study);
    await tab.click(`#cad-study-list button[data-study="${added}"]`); await tab.waitForTimeout(500);
    await runAndWait(2);
    result.electric = await lastRun();
    // a long run cancelled at once
    await tab.click('#cad-study-list button[data-study="study94"]'); await tab.waitForTimeout(500);
    await tab.click('#cad-study-run-button');
    await tab.waitForSelector('#cad-study-cancel', {timeout: 10000}).catch(() => {});
    await tab.waitForTimeout(300);
    await tab.click('#cad-study-cancel').catch(() => {});
    await tab.waitForFunction(() => /cancelled/.test(document.querySelector('#cad-study-run-status')?.textContent ?? ''), null, {timeout: 60000}).catch(() => {});
    result.cancelled = await tab.evaluate(() => ({status: document.querySelector('#cad-study-run-status')?.textContent ?? '', runs: document.querySelectorAll('#cad-results details').length}));
    await tab.screenshot({path: join(out, 'y-studies.png')});
    await tab.close();
    const ohms = s => { const m = /: ([\d.]+) mΩ/.exec(s); return m ? Number(m[1]) / 1000 : NaN; };
    const R = 0.02 / (1e5 * 5e-5), P = 0.1 ** 2 / R, T = 300 + P * 4 / (2000 * 500 * 1e-6);
    const j = result.joule ?? {cells: []}, temp = j.cells.find(c => / K$/.test(c)) ?? '';
    check('Y version 10: a Joule study run as a job (4 mΩ, 2.5 W, 310 K at 4 s), an electric study added and run, a run cancelled',
      opened && result.progress.some(t => /^Meshing|^Solving/.test(t)) && Math.abs(ohms(j.resistance ?? '') - R) < 1e-9
      && j.cells.includes('2.5 W') && temp === `${T}–${T} K` && /t = 4 s \(step 4 of 4\) · fields saved/.test(j.label) && j.maps.includes('potential')
      && result.map.canvas && result.map.legend === 'Blue 0 V — Red 0.1 V'
      && result.added.list.length === 3 && /^Undo: Add study/.test(result.added.undo)
      && Math.abs(ohms(result.electric?.resistance ?? '') - R) < 1e-9 && result.electric.count === 2
      && /^The run was cancelled\. Nothing was saved/.test(result.cancelled.status) && result.cancelled.runs === 2,
      {...result, expected: {R, P, T}});
  }

  // ---- Z: version 11 panels with Studio's operations, and a structural record's results ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    // the server's example record of a bar in tension, for the map on the deformed shape
    const tension = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_tension;
    const z = await tab.evaluate(async (tension) => {
      const M = await import('/workspace-assets/workspace-cad-materials.mjs');
      const S = await import('/workspace-assets/workspace-cad-studies.mjs');
      const P = await import('/workspace-assets/workspace-cad-physics.mjs');
      // Studio's current document version: the operations act on a model of that version only
      const {CAD_DOCUMENT_VERSION} = await import('/workspace-assets/workspace-cad-schema.mjs');
      const f32 = a => { const b = new Uint8Array(new Float32Array(a).buffer); let s = ''; for (const x of b) s += String.fromCharCode(x); return btoa(s); };
      const u32 = a => { const b = new Uint8Array(new Uint32Array(a).buffer); let s = ''; for (const x of b) s += String.fromCharCode(x); return btoa(s); };
      const left = 'body3/extrude2/sketch1/side/left', right = 'body3/extrude2/sketch1/side/right', start = 'body3/extrude2/sketch1/start';
      // the model as Studio holds it: the current document version (an older part model is read as 14)
      let doc = {format: 'openphysics-cad', version: CAD_DOCUMENT_VERSION, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [], commands: [],
        materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50}], bodies: [], interfaces: [], conditions: [],
        studies: [{id: 'study93', name: 'Warm-up', kind: 'transient_heat', initial_kelvin: 300, time: {end_s: 4, steps: 4}}]};
      const host = document.createElement('div'); host.id = 'v11-check';
      host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
      document.body.append(host);
      const labels = [], notes = [];
      const selection = {faces: [left]};
      const reply = {ok: true, bodies: [{id: 'body3', face_table: [{reference: left, area_mm2: 50}, {reference: right, area_mm2: 50}, {reference: start, area_mm2: 200}]},
        {id: 'body5', face_table: []}], contacts: [{bodies: ['body3', 'body5'], tag: '~body3|body5', area_mm2: 50, faces: []}]};
      const mount = (records = []) => { host.replaceChildren(); const box = document.createElement('div'); host.append(box);
        M.mountPhysicsPanels(box, doc, reply, {word: en => en, apply: (next, label) => { doc = next; labels.push(label.en); mount(records); }, ops: P, state: {}, records,
          settings: {h_mm: 2}, onNotice: n => notes.push(n), selection, render: () => mount(records)}); };
      mount();
      const q = s => host.querySelector(s);
      // the elastic properties of mat90, one Apply
      const prop = k => q(`#cad-materials li[data-material="mat90"] input[data-property="${k}"]`);
      prop('young_modulus').value = '2e11'; prop('poisson_ratio').value = '0.3'; prop('thermal_expansion').value = '1.2e-5';
      // Apply by its action: a version 14 model puts each table property's "Table…" before it
      q('#cad-materials li[data-material="mat90"] button[data-action="apply-material"]').click();
      const material = {...doc.materials[0]};
      // a displacement with x only, then all three 0 offers a fixed support
      const kind = q('#cad-condition-form select');
      const kinds = [...kind.options].map(o => o.value);
      kind.value = 'displacement'; kind.dispatchEvent(new Event('change'));
      const fields = () => [...q('#cad-condition-fields').querySelectorAll('input')].map(i => i.dataset.field);
      const dispFields = fields();
      q('input[data-field="dx"]').value = '0.25';
      q('#cad-condition-form').requestSubmit();
      const disp = doc.conditions.find(c => c.kind === 'displacement');
      const k2 = q('#cad-condition-form select'); k2.value = 'displacement'; k2.dispatchEvent(new Event('change'));
      for (const f of ['dx', 'dy', 'dz']) { const i = q(`input[data-field="${f}"]`); i.value = '0'; i.dispatchEvent(new Event('input')); }
      const hint = !q('#cad-condition-fixed-hint').hidden;
      q('#cad-condition-fixed-hint button').click();
      const afterHint = q('#cad-condition-form select').value;
      // Replace the displacement with a fixed support; a force on the right face
      q('#cad-condition-form label input[type=checkbox]').checked = true;
      q('#cad-condition-form').requestSubmit();
      selection.faces = [right];
      const k3 = q('#cad-condition-form select'); k3.value = 'force'; k3.dispatchEvent(new Event('change'));
      q('input[data-field="fx"]').value = '0'; q('input[data-field="fy"]').value = '-500'; q('input[data-field="fz"]').value = '0';
      q('#cad-condition-form').requestSubmit();
      const conditions = doc.conditions.map(c => ({...c}));
      // the structural remover
      selection.faces = [right];
      q('button[data-category="structural"]').click();
      const removed = doc.conditions.map(c => c.kind);
      // studies: add a thermo-structural study, load it by the warm-up, try to delete the warm-up
      const sHost = document.createElement('div'); host.append(sHost);
      const state = {};
      const mountStudies = () => { sHost.replaceChildren(); S.mountStudiesPanel(sHost, doc, state, {word: en => en, ops: P,
        apply: (next, label) => { doc = next; labels.push(label.en); mountStudies(); }, separated: [['body3', 'body5']]}); };
      mountStudies();
      const newKinds = [...sHost.querySelectorAll('#cad-study-new-kind option')].map(o => o.value);
      sHost.querySelector('#cad-study-new-kind').value = 'thermo_structural'; sHost.querySelector('#cad-study-add').click();
      const added = doc.studies.at(-1);
      sHost.querySelector(`#cad-study-list button[data-study="${added.id}"]`).click(); mountStudies();
      const heatOptions = [...sHost.querySelectorAll('#cad-study-heat option')].map(o => o.value);
      sHost.querySelector('#cad-study-heat').value = 'study93';
      sHost.querySelector('#cad-study-reference').value = '295';
      sHost.querySelector('#cad-study-form').requestSubmit();
      const edited = {...doc.studies.at(-1)};
      const overlap = sHost.querySelector('#cad-study-overlap');
      const overlapShown = !overlap.hidden ? overlap.textContent : '';
      const line = sHost.querySelector(`#cad-study-list button[data-study="${added.id}"]`).textContent;
      sHost.querySelector('#cad-study-list button[data-study="study93"]').click(); mountStudies();
      sHost.querySelector('#cad-study-delete').click();
      const inUse = sHost.querySelector('#cad-studies-note').textContent;
      // a thermo-structural record (section 10's shape, written here, without maps) and the server's
      // tension record in Results: tables, then a von Mises map on the deformed shape
      const record = {result: 'cad-structural-v1', run: 'z1', document: doc, study: added.id, maps: 'not kept', settings: {h_mm: 2},
        values: {heat: {times_s: [0, 4]}, structure: {reactions_n: {[doc.conditions[0].id]: [0, 500, 0]}, loads_n: {}, force_balance_n: [0, 0, 0],
          overlaps: {'~body3|body5': {max_overlap_mm: 0.0042}}, load_time_s: 4,
          bodies: {body3: {volume_mm3: 1000, max_displacement_mm: 0.01, max_von_mises_pa: 3e7, min_principal_pa: -2e7, max_principal_pa: 2e7}},
          load_work_j: 0.25, stress_work_j: 0.25}}};
      mount([record, tension]);
      await new Promise(r => setTimeout(r, 800));
      // stage 8 (item 9): the map is chosen in the run's box and drawn in the centre Graphics view
      const tselect = [...host.querySelectorAll('#cad-results details')].at(-1).querySelector('select');
      tselect.value = 'von_mises'; tselect.dispatchEvent(new Event('change'));
      await new Promise(r => setTimeout(r, 1500));
      const d = host.querySelector('#cad-results details'), centre = document.getElementById('canvas');
      const t = [...host.querySelectorAll('#cad-results details')].at(-1);
      const tensionMap = {open: t.open, map: t.querySelector('select')?.value ?? '', canvas: !!centre.querySelector('canvas.cad-structure-map-canvas'),
        legend: centre.querySelector('.cad-structure-legend')?.textContent ?? '', scale: centre.querySelector('.cad-structure-scale')?.textContent ?? '',
        cells: [...t.querySelectorAll('td')].map(x => x.textContent)};
      const results = {summary: d?.querySelector('summary')?.textContent ?? '', load: d?.querySelector('.cad-structure-load')?.textContent ?? '',
        cells: [...(d?.querySelectorAll('td') ?? [])].map(x => x.textContent), checks: d?.querySelector('.cad-structure-checks')?.textContent ?? '',
        overlap: d?.querySelector('.cad-structure-overlap')?.textContent ?? '', maps: !!d?.querySelector('select')};
      return {kinds, material, dispFields, disp, hint, afterHint, conditions, removed, newKinds, heatOptions, edited, overlapShown, line, inUse, results, tensionMap, labels};
    }, tension);
    await tab.screenshot({path: join(out, 'z-structures.png')});
    await tab.close();
    const c = z.conditions;
    check('Z version 11: elastic properties, structural conditions, structural studies and results with the document operations',
      ['fixed', 'displacement', 'symmetry', 'pressure', 'force'].every(k => z.kinds.includes(k))
      && z.material.young_modulus === 2e11 && z.material.poisson_ratio === 0.3 && z.material.thermal_expansion === 1.2e-5
      && z.dispFields.join() === 'dx,dy,dz' && z.disp && z.disp.dx === 0.25 && !('dy' in z.disp) && !('dz' in z.disp)
      && z.hint && z.afterHint === 'fixed'
      && c.length === 2 && c[0].kind === 'fixed' && c[1].kind === 'force' && c[1].fy === -500
      && z.removed.join() === 'fixed'
      && z.newKinds.includes('thermo_structural') && z.heatOptions.join() === ',study93'
      && z.edited.kind === 'thermo_structural' && z.edited.reference_kelvin === 295 && z.edited.heat === 'study93'
      && /body3 · body5/.test(z.overlapShown) && /stress-free at 295 K, loaded by Warm-up at its end/.test(z.line)
      && /^Study study93 \(Warm-up\) is the heat solve of /.test(z.inUse)
      && /Loaded by the temperature of its heat solve at t = 4 s/.test(z.results.load) && z.results.cells.includes('(0, 500, 0) N · 500 N')
      && /^Force balance \(0, 0, 0\) N/.test(z.results.checks) && /body3 · body5 by up to 4\.2 µm/.test(z.results.overlap)
      && !z.results.maps && z.tensionMap.open && z.tensionMap.map === 'von_mises' && z.tensionMap.canvas && z.tensionMap.legend === 'Blue 20 MPa — Red 20 MPa'
      && /^displacements drawn × [\d,.]+ \(automatic/.test(z.tensionMap.scale) && z.tensionMap.cells.some(c => / N · 1000 N$/.test(c))
      && z.labels.includes('Change properties of mat90') && z.labels.includes('Remove 1 face from structural conditions'),
      z);
  }

  // ---- ZR: a version 11 structural study run as a job on the stage 6b server ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const face = side => `body3/extrude2/sketch1/${side}`;
    // a 20 × 10 × 5 mm aluminium bar pulled by 1000 N along x, held by axial supports only (x on the
    // left face, y on the bottom, z on the start cap), so that the field is linear and P1 exact:
    // σ = F / A = 1000 N / 50 mm² = 20 MPa, δ = F L / (E A) = 5.714 µm, the left reaction −1000 N
    const bar = {format: 'openphysics-cad', version: 11, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Aluminium', thermal_conductivity: 167, young_modulus: 7e10, poisson_ratio: 0.33}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'displacement', dx: 0, faces: [face('side/left')], unresolved: []},
        {id: 'bc92', kind: 'displacement', dy: 0, faces: [face('side/bottom')], unresolved: []},
        {id: 'bc93', kind: 'displacement', dz: 0, faces: [face('start')], unresolved: []},
        {id: 'bc94', kind: 'force', fx: 1000, fy: 0, fz: 0, faces: [face('side/right')], unresolved: []}],
      studies: [{id: 'study95', name: 'Tension', kind: 'structural'}]};
    await tab.setInputFiles('#session-file', {name: 'tension.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    const seen = new Set();
    await tab.click('#cad-study-run-button').catch(() => {});
    for (let i = 0; i < 480; i++) {
      await tab.waitForTimeout(250);
      const st = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''); if (st) seen.add(st);
      if (await tab.evaluate(() => !!document.querySelector('#cad-results .cad-structure-results'))) break;
    }
    await tab.waitForTimeout(1500);
    const run = await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details')].at(-1);
      return d ? {summary: d.querySelector('summary').textContent, cells: [...d.querySelectorAll('td')].map(x => x.textContent),
        checks: d.querySelector('.cad-structure-checks')?.textContent ?? '', map: d.querySelector('select')?.value ?? '',
        canvas: !!document.querySelector('#canvas canvas.cad-structure-map-canvas'), legend: document.querySelector('#canvas .cad-structure-legend')?.textContent ?? '',
        scale: d.querySelector('.cad-structure-scale')?.textContent ?? ''} : null; });
    await tab.screenshot({path: join(out, 'zr-structural-run.png')});
    await tab.close();
    // a support or a load reads by its kind, its id after it ("prescribed displacement (bc91)"), its force beside it
    const r = run ?? {cells: []}, at = id => r.cells.findIndex(c => c.endsWith(` (${id})`)), row = id => r.cells.slice(at(id), at(id) + 2);
    // the far corner moves by the axial stretch and the Poisson contraction across: ε = σ / E,
    // |u| = ε · √(L² + (ν H)² + (ν D)²) with L 20, H 10, D 5 mm (5.811 µm; the stretch alone 5.714 µm)
    const strain = 2e7 / 7e10, delta = strain * Math.hypot(20, 0.33 * 10, 0.33 * 5);   // mm
    check('ZR version 11: a structural study run as a job (bar in tension: reaction −1000 N, 20 MPa, corner 5.811 µm, work F²L/(EA))',
      opened && [...seen].some(t => /^Solving the structure|^Meshing/.test(t)) && !!run && /Tension · current model/.test(r.summary)
      && JSON.stringify(row('bc91')) === JSON.stringify(['prescribed displacement (bc91)', '(−1000, 0, 0) N · 1000 N'])
      && JSON.stringify(row('bc94')) === JSON.stringify(['force (bc94)', '(1000, 0, 0) N · 1000 N'])
      && r.cells.includes(`${Number((delta * 1e3).toPrecision(4))} µm`) && r.cells.includes('20 MPa')
      && /work of the loads 0\.005714 J/.test(r.checks)
      && r.map === 'von_mises' && r.canvas && /^Blue 20 MPa — Red 20 MPa$/.test(r.legend),
      {opened, progress: [...seen], run, expected: {delta_mm: delta}});
  }

  // ---- W: a version 12 sweep run as a job, its results, one point run, exports, comparison, cancel ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    // a bar 10 × 5 mm in section, σ = 10⁵ S/m, 0.1 V across its length L: R = L / (σ A), exact for P1 on
    // this linear field; L = 10, 20, 40 mm give 2, 4 and 8 mΩ; L = 100 000 mm exceeds the element limit
    const bar = {format: 'openphysics-cad', version: 12, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Bar', thermal_conductivity: 10, electrical_conductivity: 100000}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'potential', volts: 0.1, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'potential', volts: 0, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study93', name: 'Resistance', kind: 'electric'},
        {id: 'study94', name: 'Length', kind: 'sweep', study: 'study93', parameter: {kind: 'dimension', sketch: 'sketch1', constraint: 'width'}, values: [10, 20, 40, 100000]}]};
    await tab.setInputFiles('#session-file', {name: 'sweep.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    const result = {opened};
    const count = sel => tab.evaluate(s => document.querySelectorAll(s).length, sel);
    const runAndWait = async (selector, n) => {
      const seen = new Set();
      await tab.click('#cad-study-run-button');
      for (let i = 0; i < 480; i++) {
        await tab.waitForTimeout(250);
        const st = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''); if (st) seen.add(st);
        if ((await count(selector)) >= n) break;
      }
      await tab.waitForTimeout(800);
      return [...seen];
    };
    const download = async click => { const [d] = await Promise.all([tab.waitForEvent('download', {timeout: 60000}), click()]);
      const path = await d.path(); return {name: d.suggestedFilename(), text: (await readFile(path)).toString('utf8')}; };
    // the sweep: estimate, run, results
    await tab.click('#cad-study-list button[data-study="study94"]'); await tab.waitForTimeout(500);
    await tab.click('#cad-study-estimate').catch(() => {});
    await tab.waitForFunction(() => (document.querySelector('#cad-study-estimate-text')?.textContent ?? '') !== '', null, {timeout: 30000}).catch(() => {});
    result.estimate = await tab.evaluate(() => document.querySelector('#cad-study-estimate-text')?.textContent ?? '');
    result.progress = await runAndWait('#cad-results .cad-sweep-results', 1);
    result.sweep = await tab.evaluate(() => { const d = document.querySelector('#cad-results .cad-sweep-results');
      return d ? {head: d.querySelector('.cad-sweep-head').textContent, cells: [...d.querySelectorAll('td')].map(x => x.textContent),
        statuses: [...d.querySelectorAll('tr[data-status]')].map(x => x.dataset.status), polylines: d.querySelectorAll('svg polyline').length,
        dots: d.querySelectorAll('svg circle').length, name: d.querySelector('select')?.value ?? ''} : null; });
    result.csv = await download(() => tab.click('#cad-results .cad-sweep-results .cad-sweep-csv'));
    // one point run as an ordinary run of the electric study (L = 20 mm)
    const runs = await count('#cad-results details');
    await tab.click('#cad-results .cad-sweep-results button[data-point="1"]');
    for (let i = 0; i < 240 && (await count('#cad-results details')) <= runs; i++) await tab.waitForTimeout(250);
    await tab.waitForTimeout(800);
    result.point = await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details')].at(-1);
      return {summary: d.querySelector('summary').textContent, resistance: d.querySelector('.cad-resistance')?.textContent ?? '',
        measured: d.querySelector('.cad-run-measured')?.textContent ?? '', exports: [...d.querySelectorAll('.cad-export-go')].map(b => b.dataset.export)}; });
    const last = s => `#cad-results details:last-of-type ${s}`;
    result.summaryCsv = await download(() => tab.click(last('.cad-export-go[data-export="summary"]')));
    result.msh = await download(() => tab.click(last('.cad-export-go[data-export="msh"]')));
    result.vtu = await download(() => tab.click(last('.cad-export-go[data-export="vtu"]')));
    result.msh.text = result.msh.text.slice(0, 40); result.vtu.text = result.vtu.text.slice(0, 200);
    // the electric study on the model itself (L = 20 mm): the same mesh as the point, so its fields compare
    await tab.click('#cad-study-list button[data-study="study93"]'); await tab.waitForTimeout(500);
    const before = await count('#cad-results details');
    await runAndWait('#cad-results details', before + 1);
    result.compare = await tab.evaluate(async () => { const d = [...document.querySelectorAll('#cad-results details')].at(-1);
      const sel = d.querySelector('.cad-compare select'); if (!sel) return null;
      sel.value = sel.options[1]?.value ?? ''; sel.dispatchEvent(new Event('change')); await new Promise(r => setTimeout(r, 300));
      const rows = [...d.querySelectorAll('.cad-compare table tr')].slice(1).map(tr => [...tr.children].map(c => c.textContent));
      const out = {rows: rows.length, differences: rows.map(r => r[3]), refusal: d.querySelector('.cad-compare-refusal')?.textContent ?? null,
        map: !!d.querySelector('.cad-compare select:nth-of-type(1)') && d.querySelectorAll('.cad-compare select').length};
      // stage 8 (item 9): a difference map chosen is drawn in the centre Graphics view under the result header
      const diff = d.querySelectorAll('.cad-compare select')[1];
      if (diff && diff.options.length > 1) { diff.value = diff.options[1].value; diff.dispatchEvent(new Event('change')); await new Promise(r => setTimeout(r, 1500)); }
      out.centre = {title: document.getElementById('cad-result-title')?.textContent ?? null, canvas: !!document.querySelector('#canvas canvas.cad-compare-canvas'),
        legend: document.querySelector('#canvas .cad-compare-legend')?.textContent ?? null, inBox: !!document.querySelector('#cad-results canvas.cad-compare-canvas')};
      return out;
    });
    // the sweep again, cancelled at once: either no point finished (a notice) or the finished points are kept
    await tab.click('#cad-study-list button[data-study="study94"]'); await tab.waitForTimeout(500);
    const sweeps = await count('#cad-results .cad-sweep-results');
    await tab.click('#cad-study-run-button');
    await tab.waitForSelector('#cad-study-cancel', {timeout: 10000}).catch(() => {});
    await tab.click('#cad-study-cancel').catch(() => {});
    for (let i = 0; i < 240; i++) { await tab.waitForTimeout(250); if (!(await count('#cad-study-cancel'))) break; }
    await tab.waitForTimeout(800);
    result.cancelled = await tab.evaluate(n => { const all = document.querySelectorAll('#cad-results .cad-sweep-results'), d = all.length > n ? all[all.length - 1] : null;
      return {status: document.querySelector('#cad-study-run-status')?.textContent ?? '', kept: !!d, statuses: d ? [...d.querySelectorAll('tr[data-status]')].map(x => x.dataset.status) : []}; }, sweeps);
    // a sweep cancelled during its second point (a 2000 mm bar meshes for some seconds): the finished
    // point is kept and the running one is recorded as cancelled (cad_document_v12.md section 9)
    await tab.evaluate(() => { const b = document.querySelector('#cad-study-list button[data-study="study94"]'); b?.click(); });
    await tab.waitForTimeout(300);
    await tab.fill('#cad-sweep-values', '10, 2000').catch(() => {});
    await tab.evaluate(() => document.querySelector('#cad-sweep-form')?.requestSubmit());
    await tab.waitForTimeout(800);
    const sweeps2 = await count('#cad-results .cad-sweep-results');
    await tab.click('#cad-study-run-button');
    await tab.waitForFunction(() => /^Point 2 of 2/.test(document.querySelector('#cad-study-run-status')?.textContent ?? ''), null, {timeout: 60000}).catch(() => {});
    await tab.click('#cad-study-cancel').catch(() => {});
    for (let i = 0; i < 240; i++) { await tab.waitForTimeout(250); if ((await count('#cad-results .cad-sweep-results')) > sweeps2 || /cancelled/.test(await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''))) break; }
    await tab.waitForTimeout(800);
    result.midCancel = await tab.evaluate(n => { const all = document.querySelectorAll('#cad-results .cad-sweep-results'), d = all.length > n ? all[all.length - 1] : null;
      return {kept: !!d, head: d?.querySelector('.cad-sweep-head')?.textContent ?? '', statuses: d ? [...d.querySelectorAll('tr[data-status]')].map(x => x.dataset.status) : [],
        status: document.querySelector('#cad-study-run-status')?.textContent ?? ''}; }, sweeps2);
    await tab.screenshot({path: join(out, 'w-sweep.png')});
    await tab.close();
    const R = L => L * 1e-3 / (1e5 * 5e-5), mohm = s => { const m = /: ([\d.]+) mΩ/.exec(s); return m ? Number(m[1]) / 1000 : NaN; };
    const sw = result.sweep ?? {cells: [], statuses: []}, csvLines = result.csv.text.split('\n');
    const cancelOk = /cancelled/i.test(result.cancelled.status) || (result.cancelled.kept && result.cancelled.statuses.includes('cancelled'));
    check('W version 12: a sweep run as a job (R = L/(σA): 2, 4, 8 mΩ, one point refused), a point run, exports, comparison, cancel',
      opened && result.estimate !== '' && result.progress.some(t => /^Point \d of 4 · /.test(t))
      && /over 4 values: 3 done, 1 refused\./.test(sw.head) && sw.statuses.join() === 'done,done,done,refused' && sw.name === 'resistance_ohm'
      && ['0.002 Ω', '0.004 Ω', '0.008 Ω'].every(v => sw.cells.includes(v)) && sw.polylines === 1 && sw.dots === 3
      && result.csv.name === 'Bar-study94.csv' && csvLines[0].startsWith('value,status,code,resistance_ohm') && csvLines[4].startsWith('100000,refused,CAD_MESH_LIMIT')
      && /Run \d+ · Resistance/.test(result.point.summary) && Math.abs(mohm(result.point.resistance) - R(20)) < 1e-9 && /^Took /.test(result.point.measured)
      && ['summary', 'msh', 'vtu', 'bundle'].every(x => result.point.exports.includes(x))
      && result.summaryCsv.name === 'Bar-study93.csv' && result.summaryCsv.text.startsWith('name,value\nresistance_ohm,')
      && result.msh.text.startsWith('$MeshFormat') && result.vtu.name.endsWith('.vtu') && result.vtu.text.includes('<VTKFile')
      && result.compare && result.compare.rows > 0 && result.compare.differences.every(d => d === '0' || /^0 /.test(d) || d === '—') && result.compare.refusal === null
      && /^Run \d+ − run \d+ · /.test(result.compare.centre?.title ?? '') && result.compare.centre.canvas && !result.compare.centre.inBox
      && /\(lower here\) — Red .* \(higher here\)$/.test(result.compare.centre.legend ?? '')
      && cancelOk,
      {...result, expected: {R10: R(10), R20: R(20), R40: R(40)}});
    check('W2 version 12: a sweep cancelled during its second point keeps the finished point, the running one cancelled',
      result.midCancel.kept && result.midCancel.statuses.join() === 'done,cancelled' && /over 2 values: 1 done, 1 cancelled\./.test(result.midCancel.head),
      result.midCancel);
  }

  // ---- CU: stage 7c, a real Replace… of a STEP file, then Undo and Redo of its contact flags ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    // two 10 mm boxes, the second at x 10..20 and y y0..y0+10: touching over the plane x = 10
    const k = (id, kind, f) => ({id, kind, ...f});
    const rect = (sid, p, x0, y0) => ({op: 'sketch', id: sid, plane: 'XY',
      points: [[p + 'a', x0, y0], [p + 'b', x0 + 10, y0], [p + 'c', x0 + 10, y0 + 10], [p + 'd', x0, y0 + 10]].map(([id, x, y]) => ({id, xy: [x, y]})),
      lines: [[p + '1', p + 'a', p + 'b'], [p + '2', p + 'b', p + 'c'], [p + '3', p + 'c', p + 'd'], [p + '4', p + 'd', p + 'a']].map(([id, start, end]) => ({id, start, end})),
      arcs: [], circles: [], constraints: [k(p + 'x', 'coordinate', {point: p + 'a', axis: 'x', value: x0}), k(p + 'y', 'coordinate', {point: p + 'a', axis: 'y', value: y0}),
        k(p + 'h1', 'horizontal', {line: p + '1'}), k(p + 'v1', 'vertical', {line: p + '2'}), k(p + 'h2', 'horizontal', {line: p + '3'}), k(p + 'v2', 'vertical', {line: p + '4'}),
        k(p + 'w', 'length', {line: p + '1', value: 10}), k(p + 'h', 'length', {line: p + '2', value: 10})]});
    const boxes = (y0, swap = false, depth = 10) => {
      const first = [rect('sketch1', 'a', 0, 0), {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth, flip: false}];
      const second = [rect('sketch4', 'b', 10, y0), {op: 'extrude', id: 'extrude5', sketch: 'sketch4', body: 'body6', operation: 'new', depth, flip: false}];
      return {format: 'openphysics-cad', version: 13, name: 'Boxes', unit: 'mm', next_id: 100, files: [], workplanes: [],
        commands: swap ? [...second, ...first] : [...first, ...second], materials: [], bodies: [], interfaces: [], conditions: [], studies: []};
    };
    const exported = async (y0, swap, depth) => (await (await tab.request.post(base + '/api/model3d/cad/step-export', {data: {doc: boxes(y0, swap, depth)}})).json()).text;
    // a file written again with every entity numbered 1000 higher (section 1.4: STEP numbers anew)
    const shifted = (text, by = 1000) => { const k = text.indexOf('DATA;'); return text.slice(0, k) + text.slice(k).replace(/#(\d+)/g, (_, n) => '#' + (Number(n) + by)); };
    const [before, after, taller] = [await exported(3), await exported(5), await exported(5, false, 12)];
    // the taller file numbered anew again: no solid at the imports' numbers, two candidates, neither meets
    const [renumbered, refusedFile] = [shifted(after), shifted(taller, 2000)];
    const listed = (await (await tab.request.post(base + '/api/model3d/cad/step-list', {data: {name: 'boxes.step', text: before ?? ''}})).json()).solids ?? [];
    const digest = await tab.evaluate(async text => {
      const bytes = new TextEncoder().encode(text), hash = await crypto.subtle.digest('SHA-256', bytes);
      return {sha256: [...new Uint8Array(hash)].map(b => b.toString(16).padStart(2, '0')).join(''), bytes: bytes.length};
    }, before);
    const doc = {format: 'openphysics-cad', version: 13, name: 'Imported boxes', unit: 'mm', next_id: 20,
      files: [{id: 'file1', name: 'boxes.step', ...digest, text: before}], workplanes: [],
      commands: listed.map((x, i) => ({op: 'import', id: `import${2 + 2 * i}`, file: 'file1', body: `body${3 + 2 * i}`, item: x.item, occurrence: x.occurrence})),
      materials: [], bodies: [], interfaces: [{bodies: ['body3', 'body5'], state: 'separated'}], conditions: [], studies: []};
    // a fixed temperature on one face of body3, so that a remap leaves it to pick again
    const faced = await (await tab.request.post(base + '/api/model3d/cad/replay', {data: {doc}})).json();
    const held = faced.bodies?.find(b => b.id === 'body3')?.face_table?.find(f => f.reference)?.reference ?? null;
    doc.conditions = held ? [{id: 'bc9', kind: 'fixed_temperature', kelvin: 300, faces: [held], unresolved: []}] : [];
    await tab.setInputFiles('#session-file', {name: 'boxes.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    const opened = await tab.waitForSelector('#cad-step-files', {timeout: 60000}).then(() => true).catch(() => false);
    const settle = async () => { await tab.waitForTimeout(300);
      await tab.waitForFunction(() => document.querySelector('#mp-messages')?.dataset.m3State === 'checked', null, {timeout: 60000}).catch(() => {});
      await tab.waitForTimeout(300); };
    const flagged = () => tab.evaluate(() => [...document.querySelectorAll('#cad-contact-rows li[data-flagged="true"]')].map(li => [li.dataset.contact, li.dataset.status]));
    const result = {opened, listed: listed.length, open: await flagged()};
    await tab.setInputFiles('#cad-step-files input[data-replace-file="file1"]', {name: 'boxes-moved.step', mimeType: 'application/step', buffer: Buffer.from(after)});
    await settle();
    result.replaced = await flagged();
    result.undoTitle = await tab.getAttribute('#undo-edit', 'title');
    await tab.click('#undo-edit'); await settle();
    result.undone = await flagged();
    await tab.click('#redo-edit'); await settle();
    result.redone = await flagged();
    // the same file numbered anew: the imports are remapped, the condition's face goes unresolved
    const unresolved = () => tab.evaluate(() => [...document.querySelectorAll('fieldset[data-condition="bc9"] .cad-unresolved')].map(e => e.dataset.unresolvedFace));
    await tab.setInputFiles('#cad-step-files input[data-replace-file="file1"]', {name: 'boxes-renumbered.step', mimeType: 'application/step', buffer: Buffer.from(renumbered)});
    await settle();
    result.remap = {lines: await tab.evaluate(() => [...document.querySelectorAll('#cad-step-files .cad-step-files-remapped')].map(p => p.textContent)),
      unresolved: await unresolved(), undoTitle: await tab.getAttribute('#undo-edit', 'title'), held};
    // the user picks the face again: body3's face that is not yet held, under its new number
    const fresh = await tab.evaluate(() => [...document.querySelectorAll('#cad-face-list button')].map(b => b.dataset.face).filter(f => /^body3\/import2\/face\//.test(f)));
    if (fresh.length) await tab.click(`#cad-face-list button[data-face="${fresh[0]}"]`);
    await tab.click('fieldset[data-condition="bc9"] .cad-unresolved button').catch(() => {}); await settle();
    result.repicked = {fresh: fresh.length, unresolved: await unresolved(),
      faces: await tab.evaluate(() => document.querySelector('fieldset[data-condition="bc9"] p')?.textContent ?? '')};
    // the solids numbered anew and resized: neither candidate meets the old solid, refused in words, nothing changes
    const undoBefore = await tab.getAttribute('#undo-edit', 'title');
    await tab.setInputFiles('#cad-step-files input[data-replace-file="file1"]', {name: 'boxes-taller.step', mimeType: 'application/step', buffer: Buffer.from(refusedFile)});
    await tab.waitForFunction(() => /cannot replace/.test(document.querySelector('#cad-step-files .cad-step-files-note')?.textContent ?? ''), null, {timeout: 60000}).catch(() => {});
    result.refusal = await tab.evaluate(() => document.querySelector('#cad-step-files .cad-step-files-note')?.textContent ?? '');
    result.afterRefusal = {same: (await tab.getAttribute('#undo-edit', 'title')) === undoBefore,
      file: await tab.evaluate(() => document.querySelector('#cad-step-files li span')?.textContent ?? '')};
    await tab.close();
    check('CU stage 7c: Replace… flags the changed pair, Undo/Redo the flag; a renumbered file is remapped and its face picked again; an unmatched one is refused in words',
      opened && result.listed === 2 && result.open.length === 0
      && JSON.stringify(result.replaced) === '[["~body3|body5","changed"]]' && /Replace boxes\.step by boxes-moved\.step/.test(result.undoTitle ?? '')
      && result.undone.length === 0 && JSON.stringify(result.redone) === '[["~body3|body5","changed"]]'
      && result.remap.held && result.remap.lines.length === 2 && /^import2 now reads solid #\d+ of the new file \(was #\d+\): its faces were numbered anew, so pick them again\.$/.test(result.remap.lines[0])
      && JSON.stringify(result.remap.unresolved) === JSON.stringify([result.remap.held]) && /Replace boxes-moved\.step by boxes-renumbered\.step/.test(result.remap.undoTitle ?? '')
      && result.repicked.fresh > 0 && result.repicked.unresolved.length === 0 && /^Face \d+ · plane at [xyz] = −?[\d.]+ mm$/.test(result.repicked.faces)
      && /^This STEP file cannot replace the old one: the new file has no solid \d+ at the placement import2 reads: it numbers its solids differently\. The file was not replaced; solids of the same name in the new file: #\d+ \[0\], #\d+ \[0\]\. Choose the import's solid again to use it\.$/.test(result.refusal)
      && result.afterRefusal.same && /boxes-renumbered\.step/.test(result.afterRefusal.file), result);
  }

  // ---- AS: a version 13 assembly on the stage 7a worker and server ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    let downloads = 0; tab.on('download', () => { downloads++; });
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const heater = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v13_assembly.json', import.meta.url), 'utf8'));
    await tab.setInputFiles('#session-file', {name: 'heater.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: heater}))});
    const opened = await tab.waitForSelector('#cad-assembly', {timeout: 60000}).then(() => tab.waitForSelector('#cad-canvas', {timeout: 60000})).then(() => true).catch(() => false);
    // each edit replays on the worker: wait until the reply is back
    const settle = async () => { await tab.waitForTimeout(300);
      await tab.waitForFunction(() => document.querySelector('#mp-messages')?.dataset.m3State === 'checked', null, {timeout: 60000}).catch(() => {});
      await tab.waitForTimeout(300); };
    const state = () => tab.evaluate(() => ({
      rows: [...document.querySelectorAll('#cad-instances li')].map(l => l.querySelector('button').textContent),
      constraints: [...document.querySelectorAll('#cad-constraints li')].map(l => l.dataset.constraint + (l.dataset.unresolved === 'true' ? '?' : '')),
      dof: document.querySelector('#cad-assembly-diagnostics')?.dataset.dof ?? null,
      diagnostics: document.querySelector('#cad-assembly-diagnostics')?.textContent ?? '',
      note: document.querySelector('#cad-assembly-note')?.textContent ?? '',
      unresolved: [...document.querySelectorAll('#cad-assembly-unresolved li')].map(l => l.dataset.owner + ': ' + l.textContent),
      faces: [...document.querySelectorAll('#cad-face-list button')].map(b => b.dataset.face),
      placing: document.querySelector('#cad-placement')?.dataset.instance ?? null,
      canvas: document.querySelectorAll('#cad-canvas').length,
      undo: [...document.querySelectorAll('button')].find(b => /^Undo/.test(b.title || ''))?.title ?? null}));
    const face = (inst, end) => `${inst}:body3/extrude2/sketch1/${end}`;
    const result = {opened, open: await state()};
    // the placement of the instance picked in the list
    await tab.click('#cad-instances button[data-instance="inst5"]').catch(() => {}); await tab.waitForTimeout(400);
    result.picked = (await state()).placing;
    await tab.fill('#cad-place-z', '20').catch(() => {}); await tab.click('#cad-placement-form button').catch(() => {}); await settle();
    result.placed = await state();
    // delete mate ac8, then a mate from the two faces picked in the face list
    await tab.click('#cad-constraints li[data-constraint="ac8"] button:last-of-type').catch(() => {}); await settle();
    result.deleted = await state();
    await tab.click(`#cad-face-list button[data-face="${face('inst4', 'end')}"]`).catch(() => {});
    await tab.click(`#cad-face-list button[data-face="${face('inst5', 'start')}"]`, {modifiers: ['Shift']}).catch(() => {});
    await tab.selectOption('#cad-constraint-kind', 'mate').catch(() => {}); await tab.click('#cad-constraint-add').catch(() => {}); await settle();
    result.mated = await state();
    // replace inst4's part by the plate, then confirm each face from the face list
    await tab.click('#cad-instances button[data-instance="inst4"]').catch(() => {}); await tab.waitForTimeout(400);
    await tab.click('#cad-instance-replace').catch(() => {}); await settle();
    result.replaced = await state();
    const added = result.mated.constraints.find(c => !['ac6', 'ac7'].includes(c)) ?? 'none';
    for (const [owner, end] of [['ac7', 'start'], [added, 'end']]) {
      await tab.click(`#cad-face-list button[data-face="${face('inst4', end)}"]`).catch(() => {});
      await tab.click(`#cad-assembly-unresolved li[data-owner="${owner}"] button[data-resolve]`).catch(() => {}); await settle();
    }
    result.resolved = await state();
    // a condition on an instance face
    await tab.click(`#cad-face-list button[data-face="${face('inst5', 'end')}"]`).catch(() => {});
    await tab.fill('#cad-condition-form input[data-field="kelvin"]', '350').catch(() => {});
    await tab.click('#cad-condition-form button:not([type=button])').catch(() => {}); await settle();
    result.condition = await tab.evaluate(() => ({conditions: [...document.querySelectorAll('[data-condition] legend')].map(l => l.textContent),
      note: [...document.querySelectorAll('#cad-conditions [role=status]')].map(x => x.textContent).join(' ')}));
    // the length unit of the whole assembly: placements scale with the parts
    await tab.selectOption('#cad-unit', 'cm').catch(() => {}); await settle();
    result.unit = await state();
    // Duplicate inst4's part, then replace inst4's part by the copy, which no instance shows yet: its faces
    // come from a replay of the part definition alone, and each item to confirm is offered its same-named face
    await tab.click('#cad-instances button[data-instance="inst4"]').catch(() => {}); await tab.waitForTimeout(400);
    const partsBefore = await tab.evaluate(() => [...document.querySelectorAll('#cad-instance-part option')].map(o => o.value));
    await tab.click('#cad-part-duplicate').catch(() => {}); await settle();
    const copy = await tab.evaluate(before => [...document.querySelectorAll('#cad-instance-part option')].map(o => o.value).find(v => !before.includes(v)) ?? null, partsBefore);
    if (copy) { await tab.selectOption('#cad-instance-replace-part', copy).catch(() => {}); await tab.click('#cad-instance-replace').catch(() => {}); await settle(); }
    result.copy = {part: copy, ...await state()};
    await tab.screenshot({path: join(out, 'as-assembly.png')});
    // STEP export of an assembly: refused in words, no request, no download
    await tab.evaluate(() => document.querySelector('#menu-export-step').click()); await tab.waitForTimeout(800);
    result.step = {status: await tab.evaluate(() => document.querySelector('#file-status')?.textContent ?? ''), downloads};
    await tab.close();
    const o = result.open, m = result.mated;
    check('AS1 version 13: an assembly opens with its instances, qualified faces and diagnostics',
      opened && o.rows.length === 3 && o.canvas === 1 && o.faces.length === 18 && o.faces.every(f => /^inst[345]:body3\//.test(f))
      && o.dof === '6' && /inst4 \(3 free: moving along x; moving along y; turning about the z axis/.test(o.diagnostics) && /inst5 \(3 free/.test(o.diagnostics),
      {opened, open: o});
    check('AS2 version 13: the picked instance is placed and solved; a mate from two picked faces; replace and confirm',
      result.picked === 'inst5' && /^inst5 · Plate · at \(0, 0, 10\) mm/.test(result.placed.rows[2] ?? '') && /^Nothing moved: the constraints hold inst5/.test(result.placed.note)
      && result.deleted.dof === '9' && result.deleted.constraints.join() === 'ac6,ac7'
      && m.dof === '6' && m.constraints.length === 3 && /^Undo: Add mate constraint/.test(m.undo ?? '')
      && /^inst4 · Plate/.test(result.replaced.rows[1] ?? '') && result.replaced.unresolved.length === 2
      && result.replaced.unresolved.some(u => u.startsWith('ac7: ') && u.includes(face('inst4', 'start')))
      && result.replaced.unresolved.some(u => u.startsWith(added + ': ') && u.includes(face('inst4', 'end')))
      && /^Faces to confirm/.test(result.replaced.note)
      && result.resolved.unresolved.length === 0 && result.resolved.dof === '6' && result.resolved.constraints.every(c => !c.endsWith('?')),
      result);
    check('AS3 version 13: a fixed temperature on an instance face',
      result.condition.conditions.some(t => /350 K/.test(t)), result.condition);
    const at = row => (/at \(([^)]*)\) (\w+)/.exec(row ?? '') ?? []).slice(1);
    const [mmAt, mmUnit] = at(result.resolved.rows[2]), [cmAt, cmUnit] = at(result.unit.rows[2]);
    check('AS5 version 13: the length unit of the assembly scales its placements',
      mmUnit === 'mm' && cmUnit === 'cm' && mmAt && cmAt && mmAt.split(', ').every((v, i) => Math.abs(Number(v) / 10 - Number(cmAt.split(', ')[i])) < 1e-12)
      && result.unit.dof === '6' && result.unit.faces.length === 18 && result.unit.unresolved.length === 0,
      {mm: result.resolved.rows[2], cm: result.unit.rows[2], dof: result.unit.dof, unresolved: result.unit.unresolved});
    check('AS6 version 13: a part with no instance yet offers its same-named faces on replacement',
      !!result.copy.part && /^inst4 · /.test(result.copy.rows[1] ?? '') && result.copy.unresolved.length === 2
      && result.copy.unresolved.every(u => / · candidates: inst4:body3\/extrude2\/sketch1\/(start|end)/.test(u)),
      {part: result.copy.part, rows: result.copy.rows, unresolved: result.copy.unresolved, note: result.copy.note});
    check('AS4 version 13: STEP export of an assembly refused in words, nothing downloaded',
      /^An assembly cannot be exported to STEP in this version\./.test(result.step.status) && result.step.downloads === 0, result.step);
  }

  // ---- TB: version 14 tables, coupling and coupled results, through Studio's operations ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const tension = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_tension;
    const tb = await tab.evaluate(async (tension) => {
      const M = await import('/workspace-assets/workspace-cad-materials.mjs');
      const S = await import('/workspace-assets/workspace-cad-studies.mjs');
      const C = await import('/workspace-assets/workspace-cad-coupled-results.mjs');
      // Studio's current document version: the operations act on a model of that version only
      const {CAD_DOCUMENT_VERSION} = await import('/workspace-assets/workspace-cad-schema.mjs');
      // a 20 x 10 x 5 mm bar (body3), so that Studio's operations accept the document
      const k = (id, kind, f) => ({id, kind, ...f});
      const commands = [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}];
      let doc = {format: 'openphysics-cad', version: CAD_DOCUMENT_VERSION, name: 'Heater', unit: 'mm', next_id: 20, files: [], workplanes: [], commands,
        materials: [{id: 'mat4', name: 'Doped silicon', thermal_conductivity: 150, electrical_conductivity: {kelvin: [250, 300, 400], values: [1200, 1000, 760]}},
          {id: 'mat5', name: 'Copper', thermal_conductivity: 390, electrical_conductivity: 5.8e7}],
        bodies: [{body: 'body3', material: 'mat5'}], interfaces: [], conditions: [],
        studies: [{id: 'study9', name: 'Heater at 5 V', kind: 'joule'}, {id: 'study11', name: 'Stress', kind: 'thermo_structural', reference_kelvin: 293.15}]};
      // Studio's version 14 operations (setMaterialProperty with tables, editStudy with coupling)
      const ops = await import('/workspace-assets/workspace-cad-physics.mjs');
      const labels = [];
      const host = document.createElement('div'); host.id = 'v14-check';
      host.style.cssText = 'position:fixed;inset:20px;overflow:auto;background:#fff;z-index:9999;padding:8px';
      document.body.append(host);
      const physics = {}, studies = {selected: 'study9'};
      const mount = () => {
        host.replaceChildren();
        M.mountPhysicsPanels(host, doc, {ok: true, bodies: []}, {word: e => e, apply: (n, l) => { doc = n; labels.push(l.en); mount(); }, ops, state: physics});
        S.mountStudiesPanel(host, doc, studies, {word: e => e, ops, apply: (n, l) => { doc = n; labels.push(l.en); mount(); }});
      };
      mount();
      const q = s => host.querySelector(s), wait = () => new Promise(r => setTimeout(r, 50));
      const r = {};
      // the conductivity table: open, add a row, apply; a temperature not above the one before it is refused
      r.tabled = q('li[data-material="mat4"] input[data-property="electrical_conductivity"]').disabled;
      q('li[data-material="mat4"] button[data-table-for="electrical_conductivity"]').click(); await wait();
      const ed = () => q('.cad-table-editor[data-material="mat4"]');
      const cell = (row, col, v) => { const i = ed().querySelector(`input[data-row="${row}"][data-column="${col}"]`); i.value = v; i.dispatchEvent(new Event('input')); };
      [...ed().querySelectorAll('button')].find(b => b.textContent === 'Add row').click();
      cell(3, 'kelvin', '500'); cell(3, 'value', '610');
      ed().querySelector('button[data-action="apply-table"]').click(); await wait();
      r.table = {label: labels.at(-1), table: doc.materials[0].electrical_conductivity, points: ed()?.querySelectorAll('svg circle').length};
      cell(3, 'kelvin', '350'); ed().querySelector('button[data-action="apply-table"]').click(); await wait();
      r.order = q('#cad-physics-note').textContent;
      cell(2, 'value', 'x'); ed().querySelector('button[data-action="apply-table"]').click(); await wait();
      r.cell = q('#cad-physics-note').textContent;
      // the Joule study's coupling: no table in use (the body is copper), so the notice shows
      const set = (sel, v) => { const i = q(sel); i.value = v; i.dispatchEvent(new Event('input')); };
      set('#cad-coupling-iterations', '20'); set('#cad-coupling-relaxation', '0.5');
      r.notice = q('#cad-coupling-notes').textContent;
      q('#cad-study-form').requestSubmit(); await wait();
      r.coupling = {label: labels.at(-1), coupling: doc.studies[0].coupling};
      set('#cad-coupling-relaxation', '1.5'); q('#cad-study-form').requestSubmit(); await wait();
      r.range = q('#cad-studies-note').textContent;
      // the thermo-structural study over the steady heat: the thermoelastic heat is inert
      studies.selected = 'study11'; mount();
      q('#cad-coupling-thermoelastic').checked = true; q('#cad-coupling-thermoelastic').dispatchEvent(new Event('change'));
      r.inert = q('#cad-coupling-notes').textContent;
      // a cad-structural-v3 record's coupled results
      const out = document.createElement('div'); host.append(out);
      C.mountCoupledResults(out, {result: 'cad-structural-v3', run: 'tb1', values: {
        heat: {times_s: [0, 1, 2], bodies: {body3: {thermoelastic_w: [-0.12, -0.05]}}}, structure: {thermal_strain_min: 1.2e-4, thermal_strain_max: 9.8e-4},
        coupling: {iterations: [3, 2], temperature_change_k: [2e-7, 9e-8], displacement_change_rel: [4e-9, 1e-9]}}}, {word: e => e});
      r.results = {summary: out.querySelector('.cad-coupling-summary')?.textContent ?? '', tables: out.querySelectorAll('table').length,
        strain: out.querySelector('.cad-thermal-strain')?.textContent ?? ''};
      // a coupled thermo-elastic record's structure at each saved time (the server's series of section 10): the
      // server's bar in tension, its displacement and von Mises stress kept at 0, half and the full load
      const SR = await import('/workspace-assets/workspace-cad-structure-results.mjs');
      const dec = b64 => { const x = atob(b64), b = new Uint8Array(x.length); for (let k = 0; k < x.length; k++) b[k] = x.charCodeAt(k); return new Float32Array(b.buffer); };
      const enc = a => { const b = new Uint8Array(a.buffer); let x = ''; for (const c of b) x += String.fromCharCode(c); return btoa(x); };
      const scaled = (b64, f) => enc(dec(b64).map(v => v * f));
      const ts = tension.surface;
      const series = {...tension, result: 'cad-structural-v3', run: 'tb2', field: {...(tension.field ?? {}), saved_s: [0, 2, 4]},
        surface: {...ts, displacement: [0, 0.5, 1].map(f => scaled(ts.displacement, f)), von_mises: [0, 0.5, 1].map(f => scaled(ts.von_mises, f)),
          principal_max: [0, 0.5, 1].map(f => scaled(ts.principal_max, f)), principal_min: [0, 0.5, 1].map(f => scaled(ts.principal_min, f)),
          von_mises_min: {value: 0, unit: 'Pa'}}};
      const sbox = document.createElement('div'); document.body.append(sbox); const sstate = {};
      (await import('/workspace-assets/workspace-cad-centre.mjs')).claimCentre({kind: 'structure', key: 'tb2'});
      SR.mountStructureResults(sbox, series, sstate, {word: e => e}); await new Promise(res => setTimeout(res, 800));
      const centre = document.getElementById('canvas');
      const slider = sbox.querySelector('#cad-structure-time-tb2'), tlabel = () => sbox.querySelector('.cad-structure-time-label')?.textContent ?? '';
      r.series = {first: tlabel(), canvas: centre.querySelectorAll('.cad-structure-map canvas').length + sbox.querySelectorAll('canvas').length, legend: centre.querySelector('.cad-structure-legend')?.textContent ?? ''};
      if (slider) { slider.value = '1'; slider.dispatchEvent(new Event('input')); await new Promise(res => setTimeout(res, 300)); }
      r.series.moved = tlabel(); r.series.kept = sstate.time?.tb2 ?? null;
      sbox.remove();
      host.remove();
      return r;
    }, tension);
    await tab.close();
    check('TB version 14: a conductivity table edited, a coupling set and checked, the coupled results shown',
      tb.tabled && tb.table.label === 'Set the electrical conductivity table of mat4' && JSON.stringify(tb.table.table) === JSON.stringify({kelvin: [250, 300, 400, 500], values: [1200, 1000, 760, 610]})
      && tb.table.points === 4
      && /^The temperature of point 4 of the electrical conductivity table of material mat4 \(Doped silicon\) must be a number above the temperature before it/.test(tb.order)
      && tb.cell === 'Row 3: the value is not a number.'
      && /^No material in use has a conductivity table/.test(tb.notice) && tb.coupling.label === 'Edit study Heater at 5 V'
      && JSON.stringify(tb.coupling.coupling) === JSON.stringify({iterations: 20, relaxation: 0.5})
      && /^The relaxation of the coupling of study study9 \(Heater at 5 V\) is outside its range: above 0 and at most 1\./.test(tb.range)
      && /^The thermoelastic heat needs a transient heat study/.test(tb.inert)
      && /^Thermo-elastic coupling: at most 3 iterations in a time step, over 2 steps/.test(tb.results.summary) && tb.results.tables === 2
      && tb.results.strain === 'Thermal strain from 0.00012 to 0.00098 over the tetrahedra.'
      && tb.series.first === 't = 4 s (3 of 3)' && tb.series.canvas === 1 && /^Blue 0 Pa — Red 20 MPa/.test(tb.series.legend)
      && tb.series.moved === 't = 2 s (2 of 3)' && tb.series.kept === 1,
      tb);
  }

  // ---- TJ: version 14 coupled Joule runs, steady and transient ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const k = (id, kind, f) => ({id, kind, ...f});
    const bar = {format: 'openphysics-cad', version: 14, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Doped bar', thermal_conductivity: 10, density: 2000, specific_heat: 500,
        electrical_conductivity: {kelvin: [250, 300, 400, 500], values: [1.2e5, 1e5, 7.6e4, 6.1e4]}}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'potential', volts: 0.1, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'potential', volts: 0, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []},
        {id: 'bc95', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/left', 'body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study93', name: 'Steady heater', kind: 'joule'}, {id: 'study96', name: 'Warm-up', kind: 'joule', initial_kelvin: 300, time: {end_s: 4, steps: 4}}]};
    await tab.setInputFiles('#session-file', {name: 'bar14.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    await tab.waitForTimeout(1500);
    const runs = () => tab.evaluate(() => document.querySelectorAll('#cad-results details[data-run]').length);
    const estimates = {};
    const run = async (study, count) => {
      await tab.click(`#cad-study-list button[data-study="${study}"]`).catch(() => {}); await tab.waitForTimeout(800);
      // the estimate before the run: the typical iteration count and the time at the limit (section 9)
      await tab.click('#cad-study-estimate').catch(() => {});
      await tab.waitForFunction(() => (document.querySelector('#cad-study-estimate-text')?.textContent ?? '') !== '', null, {timeout: 60000}).catch(() => {});
      estimates[study] = await tab.evaluate(() => document.querySelector('#cad-study-estimate-text')?.textContent ?? '');
      await tab.click('#cad-study-run-button').catch(() => {});
      for (let i = 0; i < 480 && (await runs()) < count; i++) await tab.waitForTimeout(250);
      await tab.waitForTimeout(800);
      return tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details[data-run]')].at(-1); if (!d) return null;
        const s = d.querySelector('input[type=range]'); if (s) { s.value = s.max; s.dispatchEvent(new Event('input')); }
        return {summary: d.querySelector('summary').textContent, coupling: [...d.querySelectorAll('.cad-coupling-summary')].map(p => p.textContent),
          history: [...d.querySelectorAll('.cad-coupling-history tr')].length - 1, resistance: d.querySelector('.cad-resistance')?.textContent ?? '',
          heads: [...d.querySelectorAll('table')].map(t => [...t.rows[0].cells].map(c => c.textContent).join('|'))}; });
    };
    const steady = await run('study93', 1), transient = await run('study96', 2);
    await tab.screenshot({path: join(out, 'tj-coupled.png')});
    // the time warning (section 9): at 0.6 mm only the worst time is over 900 s (no warning); at 0.4 mm the
    // typical time is, and the warning shows beside the estimate while Run stays enabled
    const warnAt = async h => {
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', String(h)).catch(() => {}); await tab.waitForTimeout(500);
      await tab.click('#cad-study-estimate').catch(() => {});
      await tab.waitForFunction(h => (document.querySelector('#cad-study-estimate-text')?.textContent ?? '').length > 0
        && document.querySelector('#cad-mesh-form [name=mesh-size-mm]')?.value === String(h), h, {timeout: 60000}).catch(() => {});
      await tab.waitForTimeout(500);
      return tab.evaluate(() => ({words: document.querySelector('#cad-study-estimate-text')?.textContent ?? '',
        warning: document.querySelector('#cad-study-estimate-warning')?.textContent ?? null,
        key: document.querySelector('#cad-study-estimate-warning')?.dataset.key ?? null,
        run: !(document.querySelector('#cad-study-run-button')?.disabled ?? true)}));
    };
    const under = await warnAt(0.6), over = await warnAt(0.4);
    if (over.warning) await tab.screenshot({path: join(out, 'tj-time-warning.png')});
    await tab.close();
    const mohm = t => { const m = /: ([\d.]+) mΩ/.exec(t ?? ''); return m ? Number(m[1]) : NaN; };
    check('TJ version 14: coupled Joule runs, steady converged with its history, transient per step, resistance above 4 mΩ',
      opened && steady && transient && /^Run 1 · Steady heater/.test(steady.summary)
      && /^Electro-thermal coupling: converged in \d+ iterations \(last: temperature change .* K, conductivity change .*\)\.$/.test(steady.coupling[0] ?? '')
      && steady.history >= 2 && steady.heads.includes('Iteration|Temperature change (K)|Conductivity change')
      && mohm(steady.resistance) > 4 && mohm(steady.resistance) < 5
      && /^Run 2 · Warm-up/.test(transient.summary) && /^Electro-thermal coupling: at most \d+ iterations in a time step, over 4 steps/.test(transient.coupling[0] ?? '')
      && transient.history === 4 && transient.heads.some(h => /\|Joule heat over the step$/.test(h))
      && mohm(transient.resistance) > 4 && mohm(transient.resistance) < mohm(steady.resistance)
      && /The time is for a typical 8 iterations; at the limit of 50 iterations, about [\d,]+ s\.$/.test(estimates.study93 ?? '')
      && /The time is for a typical 9 iterations per time step; at the limit of 50 iterations, about [\d,]+ s\.$/.test(estimates.study96 ?? '')
      && under.warning === null && /about [\d,]+ s\.$/.test(under.words) && under.run
      && over.key === 'time_over_limit' && over.run
      && /^The typical time, about [\d,]+ s \(9 iterations per time step\), is over the study time limit of 900 s\. A coarser mesh shortens it\. The run can still be started; it stops at the limit\.$/.test(over.warning ?? ''),
      {steady, transient, estimates, under, over, expected: {uniform_300K_mohm: 0.02 / (1e5 * 5e-5) * 1e3}});
  }

  // ---- TS: version 14 coupled thermo-elasticity, a real run ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const k = (id, kind, f) => ({id, kind, ...f});
    const bar = {format: 'openphysics-cad', version: 14, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7800, specific_heat: 500, young_modulus: 2e11, poisson_ratio: 0.3,
        thermal_expansion: {kelvin: [250, 500], values: [1.1e-5, 1.3e-5]}}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'fixed_temperature', kelvin: 400, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study93', name: 'Warm-up', kind: 'transient_heat', initial_kelvin: 300, time: {end_s: 4, steps: 4}},
        {id: 'study94', name: 'Quench', kind: 'thermo_structural', reference_kelvin: 300, heat: 'study93', coupling: {thermoelastic: true}}]};
    await tab.setInputFiles('#session-file', {name: 'ts14.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    await tab.waitForTimeout(1500);
    await tab.click('#cad-study-list button[data-study="study94"]').catch(() => {}); await tab.waitForTimeout(800);
    await tab.click('#cad-study-run-button').catch(() => {});
    for (let i = 0; i < 720; i++) { await tab.waitForTimeout(250); if ((await tab.evaluate(() => document.querySelectorAll('#cad-results details[data-run]').length)) >= 1) break; }
    await tab.waitForTimeout(2500);
    const ts = await tab.evaluate(async () => {
      const d = [...document.querySelectorAll('#cad-results details[data-run]')].at(-1); if (!d) return null;
      const r = {summary: d.querySelector('summary').textContent, coupling: [...d.querySelectorAll('.cad-coupling-summary')].map(p => p.textContent),
        te: [...d.querySelectorAll('.cad-thermoelastic tr[data-body]')].map(tr => [...tr.cells].map(c => c.textContent)),
        strain: d.querySelector('.cad-thermal-strain')?.textContent ?? '', time: d.querySelector('.cad-structure-time-label')?.textContent ?? '',
        legend: document.querySelector('#canvas .cad-structure-legend')?.textContent ?? '', canvas: document.querySelectorAll('#canvas .cad-structure-map canvas').length + d.querySelectorAll('canvas').length};
      const s = d.querySelector('input[id^=cad-structure-time]');
      if (s) { s.value = '0'; s.dispatchEvent(new Event('input')); await new Promise(x => setTimeout(x, 500)); }
      r.moved = d.querySelector('.cad-structure-time-label')?.textContent ?? '';
      return r;
    });
    await tab.screenshot({path: join(out, 'ts-thermoelastic.png')});
    await tab.close();
    const strain = /from ([\d.e-]+) to ([\d.e-]+) over/.exec(ts?.strain ?? '') ?? [];
    check('TS version 14: coupled thermo-elasticity, its structure at each saved time, heat taken by expansion, strain within the integral of α',
      opened && ts && /^Run 1 · Quench/.test(ts.summary)
      && /^Thermo-elastic coupling: at most \d+ iterations in a time step, over 4 steps \(last: temperature change .* K, displacement change .*\)\.$/.test(ts.coupling[0] ?? '')
      && ts.te.length === 1 && ts.te[0][0] === 'body3' && Number(ts.te[0][1]) < 0
      && Number(strain[1]) > 0 && Number(strain[2]) > Number(strain[1]) && Number(strain[2]) < 1.18e-3
      && ts.time === 't = 4 s (5 of 5)' && ts.moved === 't = 0 s (1 of 5)' && ts.canvas === 1 && /^Blue .* — Red .* MPa$/.test(ts.legend),
      {...ts, expected: {strain_max_below: (1.14e-5 + 1.22e-5) / 2 * 100}});
  }

  // ---- WR: CAD wrap-up (card notice, condition legends, recompute of a study run) ----
  {
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?card=cad-blank&fresh=1&lang=${lang}`);
      await tab.waitForSelector('#cad-face-sketch', {timeout: 30000}).catch(() => {});
      await tab.waitForTimeout(1500);
      result[`notice_${lang}`] = await tab.evaluate(() => document.getElementById('file-status').textContent);
      await tab.close();
    }
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const side = s => `body3/extrude2/sketch1/side/${s}`;
    const bar = {format: 'openphysics-cad', version: 15, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Bar', thermal_conductivity: 50, electrical_conductivity: 1e6, young_modulus: 2e11, poisson_ratio: 0.3}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed_temperature', kelvin: 320, faces: [side('left')], unresolved: []},
        {id: 'bc92', kind: 'fixed_temperature', kelvin: 300, faces: [side('right')], unresolved: []},
        {id: 'bc93', kind: 'potential', volts: 0.1, faces: [side('left')], unresolved: []},
        {id: 'bc94', kind: 'potential', volts: -0.1, faces: [side('right')], unresolved: []},
        {id: 'bc95', kind: 'fixed', faces: [side('left')], unresolved: []},
        {id: 'bc96', kind: 'force', fx: 1000, fy: 0, fz: -5, faces: [side('right')], unresolved: []}],
      studies: [{id: 'study97', name: 'Resistance', kind: 'electric'}]};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    const legends = () => tab.evaluate(() => [...document.querySelectorAll('fieldset[data-condition] > legend')].map(l => l.textContent));
    result.legends_en = await legends();
    // a steady run, then the electric study run
    await tab.click('#cad-heat-run'); await tab.waitForFunction(() => document.querySelectorAll('[data-cad-heat-result]').length >= 1, null, {timeout: 120000}).catch(() => {});
    await tab.click('#cad-study-run-button');
    await tab.waitForFunction(() => document.querySelectorAll('[data-cad-heat-result]').length >= 2, null, {timeout: 120000}).catch(() => {});
    const recompute = () => tab.evaluate(() => [...document.querySelectorAll('[data-cad-heat-result]')].map(a => {
      const b = [...a.querySelectorAll('button')].find(x => /Recompute saved inputs|저장 입력으로 재계산/.test(x.textContent));
      return {study: a.dataset.study ?? null, disabled: b?.disabled ?? null, title: b?.title ?? '',
        temperature: [...a.querySelectorAll('button')].some(x => /^(Show temperature field|온도장 보기|Show CAD|CAD 보기)$/.test(x.textContent))};
    }));
    result.recompute = await recompute();
    // a click on the study run's button changes nothing
    const before = await tab.evaluate(() => [...document.querySelectorAll('[data-cad-heat-result]')].map(a => a.innerText));
    await tab.evaluate(() => [...document.querySelectorAll('[data-cad-heat-result][data-study] button')].find(x => /Recompute/.test(x.textContent))?.click());
    await tab.waitForTimeout(3000);
    result.unchanged = JSON.stringify(before) === JSON.stringify(await tab.evaluate(() => [...document.querySelectorAll('[data-cad-heat-result]')].map(a => a.innerText)));
    await tab.selectOption('#cad-language', 'ko'); await tab.waitForTimeout(1500);
    result.legends_ko = await legends();
    result.recompute_ko = await recompute();
    await tab.screenshot({path: join(out, 'wr-wrap.png')});
    await tab.close();
    const steady = result.recompute.find(r => !r.study), study = result.recompute.find(r => r.study);
    check('WR CAD wrap-up: a CAD card replaces the opening notice; electric and structural conditions named with their values; a study run is not recomputed as steady heat; only the run with a temperature field offers it, in English and Korean',
      /^Blank CAD sketch added to this project/.test(result.notice_en) && /^빈 CAD 스케치 모델을 프로젝트에 추가했습니다/.test(result.notice_ko)
      && opened && result.legends_en.includes('bc93 · potential · 0.1 V') && result.legends_en.includes('bc94 · potential · −0.1 V')
      && result.legends_en.includes('bc95 · fixed support') && result.legends_en.includes('bc96 · force · (1000, 0, −5) N')
      && result.legends_ko.includes('bc93 · 전위 · 0.1 V') && result.legends_ko.includes('bc95 · 고정 지지') && result.legends_ko.includes('bc96 · 힘 · (1000, 0, −5) N')
      && steady?.disabled === false && study?.disabled === true && /Studies/.test(study?.title ?? '') && result.unchanged
      // the steady run holds a temperature field and offers it; the electric run holds none, so it offers no such button
      && steady?.temperature === true && study?.temperature === false
      && result.recompute_ko?.find(r => !r.study)?.temperature === true && result.recompute_ko?.find(r => r.study)?.temperature === false, result);
  }

  // ---- WG: the results maps keep their WebGL contexts across renders ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    // count every WebGL context the page creates, before any page script runs
    await tab.addInitScript(() => {
      window.__glMade = 0; const get = HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext = function (type, ...rest) {
        const had = this.__gl; const context = get.call(this, type, ...rest);
        if (context && /webgl/.test(type) && !had) { this.__gl = true; window.__glMade++; }
        return context;
      };
    });
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const side = s => `body3/extrude2/sketch1/side/${s}`;
    const bar = {format: 'openphysics-cad', version: 15, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7800, specific_heat: 500, young_modulus: 2e11, poisson_ratio: 0.3, thermal_expansion: 1.2e-5}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed_temperature', kelvin: 320, faces: [side('left')], unresolved: []},
        {id: 'bc92', kind: 'fixed_temperature', kelvin: 300, faces: [side('right')], unresolved: []},
        {id: 'bc95', kind: 'fixed', faces: [side('left')], unresolved: []},
        {id: 'bc96', kind: 'force', fx: 1000, fy: 0, fz: 0, faces: [side('right')], unresolved: []}],
      studies: [{id: 'study97', name: 'Load', kind: 'structural'},
        {id: 'study98', name: 'Warm', kind: 'transient_heat', initial_kelvin: 300, time: {end_s: 2, steps: 2}},
        {id: 'study99', name: 'Warm load', kind: 'thermo_structural', heat: 'study98', reference_kelvin: 300}]};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    for (const [id, n] of [['study97', 1], ['study99', 2]]) {
      await tab.waitForSelector(`#cad-study-list button[data-study="${id}"]`, {timeout: 60000}).catch(() => {});
      await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(500);
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForFunction(m => document.querySelectorAll('[data-cad-heat-result]').length >= m, n, {timeout: 300000}).catch(() => {});
    }
    // open the runs so that their structure maps are drawn
    const openRuns = () => tab.evaluate(() => { for (const m of document.querySelectorAll('.cad-structure-map')) for (let d = m.closest('details'); d; d = d.parentElement.closest('details')) d.open = true; });
    await openRuns();
    await tab.waitForTimeout(1500);
    const state = () => tab.evaluate(() => {
      const c = document.getElementById('cad-canvas'), g = c && (c.getContext('webgl2') || c.getContext('webgl'));
      return {made: window.__glMade, maps: document.querySelectorAll('canvas.cad-structure-map-canvas').length, mainLost: c ? !g || g.isContextLost() : null};
    });
    const before = await state();
    for (let i = 0; i < 24; i++) {
      await tab.click('#cad-face-list button >> nth=0'); await tab.waitForTimeout(150);
      if (i % 2 === 1) { await tab.selectOption('#cad-language', i % 4 === 1 ? 'ko' : 'en'); await tab.waitForTimeout(800); }
    }
    await tab.selectOption('#cad-language', 'en'); await tab.waitForTimeout(800);
    // a render opens only the newest run again; open the other one so that both maps are drawn once more
    await openRuns(); await tab.waitForTimeout(800);
    const after = await state();
    // stage 8 (item 9): the map holds the centre view; Show model brings the main view back
    await tab.click('#cad-result-model').catch(() => {}); await tab.waitForTimeout(1200);
    const model = await state();
    // the main view still draws: a turn of the view changes its pixels
    const main = tab.locator('#cad-canvas');
    const pixels = async () => (await main.screenshot()).toString('base64');
    const p0 = await pixels();
    await tab.selectOption('#cad-view', {index: 1}).catch(() => {}); await tab.waitForTimeout(800);
    const drawn = p0 !== await pixels();
    await tab.screenshot({path: join(out, 'wg-contexts.png')});
    await tab.close();
    check('WG results maps keep their WebGL contexts: 24 face clicks and 12 language changes with a structural map shown in the Graphics view, at most 8 contexts, the main 3D view alive and drawing after Show model',
      opened && before.maps === 1 && after.maps === 1 && after.made <= 8 && model.maps === 0 && model.mainLost === false && model.made <= 8 && drawn, {before, after, model, drawn});
  }

  // ---- WX: VTU exports of runs with and without saved maps ----
  {
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(1000);
    const k = (id, kind, f) => ({id, kind, ...f});
    const side = s => `body3/extrude2/sketch1/side/${s}`;
    const bar = {format: 'openphysics-cad', version: 15, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7800, specific_heat: 500, young_modulus: 2e11, poisson_ratio: 0.3, thermal_expansion: 1.2e-5}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed_temperature', kelvin: 320, faces: [side('left')], unresolved: []},
        {id: 'bc92', kind: 'fixed_temperature', kelvin: 300, faces: [side('right')], unresolved: []},
        {id: 'bc95', kind: 'fixed', faces: [side('left')], unresolved: []}],
      studies: [{id: 'study98', name: 'Warm', kind: 'transient_heat', initial_kelvin: 300, time: {end_s: 2, steps: 2}},
        {id: 'study99', name: 'Warm load', kind: 'thermo_structural', heat: 'study98', reference_kelvin: 300}]};
    await tab.setInputFiles('#session-file', {name: 'bar.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    for (const [id, n] of [['study98', 1], ['study99', 2]]) {
      await tab.waitForSelector(`#cad-study-list button[data-study="${id}"]`, {timeout: 60000}).catch(() => {});
      await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(500);
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForFunction(m => document.querySelectorAll('details[data-run]').length >= m, n, {timeout: 300000}).catch(() => {});
    }
    await tab.waitForTimeout(1000);
    // the names in a ZIP's central directory
    const zipNames = bytes => {
      let e = bytes.length - 22; while (e >= 0 && bytes.readUInt32LE(e) !== 0x06054b50) e--;
      if (e < 0) return null;
      const names = []; let at = bytes.readUInt32LE(e + 16);
      for (let i = 0; i < bytes.readUInt16LE(e + 10); i++) {
        const n = bytes.readUInt16LE(at + 28), x = bytes.readUInt16LE(at + 30), c = bytes.readUInt16LE(at + 32);
        names.push(bytes.subarray(at + 46, at + 46 + n).toString('utf8')); at += 46 + n + x + c;
      }
      return names;
    };
    const vtu = async i => {
      await tab.evaluate(j => { document.querySelectorAll('details[data-run]')[j].open = true; }, i);
      const button = tab.locator('details[data-run]').nth(i).locator('button.cad-export-go[data-export="vtu"]');
      const label = await button.textContent().catch(() => null);
      const [d] = await Promise.all([tab.waitForEvent('download', {timeout: 120000}).catch(() => null), button.click().catch(() => {})]);
      await tab.waitForTimeout(500);
      const note = await tab.locator('details[data-run]').nth(i).locator('.cad-export-note').textContent().catch(() => null);
      if (!d) return {label, note, name: null};
      const file = join(out, 'wx-' + i + '-' + d.suggestedFilename()); await d.saveAs(file);
      const bytes = await readFile(file);
      return {label, note, name: d.suggestedFilename(), zip: zipNames(bytes), head: bytes.subarray(0, 21).toString('latin1')};
    };
    const series = await vtu(0), single = await vtu(1);
    // a refusal comes with HTTP 200 and JSON, as the CAD routes answer it (here the server without meshio)
    await tab.route('**/api/model3d/cad/export/msh', r => r.fulfill({status: 200, contentType: 'application/json',
      body: JSON.stringify({ok: false, code: 'CAD_EXPORT', refused: 'Install simcase[export] (meshio) to export the mesh.', params: {reason: 'meshio'}})}));
    const mshButton = tab.locator('details[data-run]').nth(0).locator('button.cad-export-go[data-export="msh"]');
    const [refusedDownload] = await Promise.all([tab.waitForEvent('download', {timeout: 5000}).catch(() => null), mshButton.click().catch(() => {})]);
    await tab.waitForTimeout(500);
    const refusal = await tab.locator('details[data-run]').nth(0).locator('.cad-export-note').evaluate(n => ({text: n.textContent, code: n.dataset.code ?? null})).catch(() => null);
    await tab.unroute('**/api/model3d/cad/export/msh');
    await tab.close();
    const frames = (series.zip ?? []).filter(n => /^fields_\d+\.vtu$/.test(n)).sort();
    check('WX VTU exports: a transient heat run downloads the ZIP of its 3 saved times with fields.pvd; a thermo-structural run (one map) offers and downloads one VTU',
      opened && series.label === 'Results (VTU per saved time, ZIP)' && series.name === 'Bar-study98.zip' && series.zip?.length === 4
      && frames.join() === 'fields_0.vtu,fields_1.vtu,fields_2.vtu' && series.zip.includes('fields.pvd')
      && single.label === 'Results (VTU)' && single.name === 'Bar-study99.vtu' && single.head === '<?xml version="1.0"?>',
      {series, single});
    check('WX a refused export (HTTP 200, JSON) is worded beside the buttons and saves no file',
      refusedDownload === null && refusal?.code === 'CAD_EXPORT' && /^This export cannot be written: result files need the optional extra simcase\[export\] \(meshio\)/.test(refusal?.text ?? ''),
      {downloaded: refusedDownload?.suggestedFilename() ?? null, refusal});
  }

  // ---- RL: a part whose cone and flat ends are written as revolved lines, imported through the File menu ----
  {
    const file = join(out, 'rl-frustum.step');
    let written = true;
    try {
      await writeFile(file, execFileSync(process.env.PYTHON ?? 'python3', ['-c',
        'import sys; from cad_revolved_lines import frustum; sys.stdout.write(frustum(side="line", ends="line")[0])'],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'}));
    } catch (e) { written = String(e).slice(0, 300); }
    const said = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(1000);
      if (written === true) {
        await tab.setInputFiles('#step-file', file);
        if (await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).then(() => true).catch(() => false)) {
          for (const box of await tab.$$('#cad-step-solids input[type=checkbox]:not([disabled])')) await box.check();
          await tab.click('#cad-step-import');
          await tab.waitForSelector('#cad-canvas', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(2500);
          said[lang] = await tab.evaluate(() => document.getElementById('file-status').textContent);
          // the saved model: its import carries the key
          if (lang === 'en') {
            // the saved model (Export › Model with runs, through the Save As dialog): its import carries the key
            await tab.waitForSelector('li[data-kind="import"]', {timeout: 60000}).catch(() => {});
            const done = tab.waitForEvent('download', {timeout: 60000}).catch(() => null);
            await tab.click('#file-menu-button'); await tab.click('#menu-export'); await tab.click('#menu-export-session');
            const asked = await tab.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
            if (asked) await tab.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
            const d = await done;
            const doc = d ? JSON.parse(await readFile(await d.path(), 'utf8')).document : null;
            said.imports = doc?.commands.filter(c => c.op === 'import') ?? null;
          }
        }
        if (lang === 'en') await tab.screenshot({path: join(out, 'rl-import.png')});
      }
      await tab.close();
    }
    check('RL an import reads revolved lines as the cone and planes they are, writes the key, and says how many faces',
      written === true
      && said.en === 'Imported 1 solid from rl-frustum.step into the new model rl-frustum: body3. Each solid is one body; the file is kept in the model. 3 faces written as revolved lines were read as the cylinders, cones and planes they are (body3).'
      && said.ko === 'rl-frustum.step에서 솔리드 1개를 가져와 새 모델 rl-frustum을(를) 만들었습니다: body3. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다. 회전 직선으로 적힌 면 3개를 원래의 원기둥·원뿔·평면으로 읽었습니다(body3).'
      && said.imports?.length === 1 && JSON.stringify(Object.keys(said.imports[0]).slice(0, 7)) === '["op","id","file","body","item","occurrence","surfaces"]'
      && said.imports[0].surfaces === 'analytic',
      {written, said});
  }

  // ---- SI: STEP import messages and dialog ----
  {
    const stepFile = name => new URL(`../../tests/simcase/data/cad_step/${name}`, import.meta.url).pathname;
    const result = {};
    // pick every closed solid of a chosen file and import them; Messages once the dialog has closed
    const importInto = async (tab, name) => {
      await tab.setInputFiles('#step-file', stepFile(name));
      if (!await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).then(() => true).catch(() => false)) return null;
      for (const box of await tab.$$('#cad-step-solids input[type=checkbox]:not([disabled])')) await box.check();
      await tab.click('#cad-step-import');
      await tab.waitForSelector('#cad-canvas', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(2500);
      return tab.evaluate(() => document.getElementById('file-status').textContent);
    };
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(1000);
      result[`new_${lang}`] = await importInto(tab, 'two_solids.step');
      if (lang === 'en') result.into_en = await importInto(tab, 'box_mm.step');
      // a replay the worker refuses (the timeout a large file gives): Messages must not say the import was made
      if (lang === 'en') {
        const fresh = await browser.newPage({viewport: {width: 1440, height: 900}});
        fresh.on('pageerror', e => errors.push(String(e)));
        await fresh.goto(base + '/workspace?fresh=1&lang=en'); await fresh.waitForTimeout(1000);
        const before = await fresh.evaluate(() => document.getElementById('file-status').textContent);
        await fresh.route('**/api/model3d/cad/replay', r => r.fulfill({status: 200, contentType: 'application/json',
          body: JSON.stringify({ok: false, code: 'CAD_WORKER', refused: 'The CAD worker took longer than 20 s', params: {reason: 'timeout'}})}));
        await importInto(fresh, 'box_mm.step');
        result.refused_en = {messages: await fresh.evaluate(() => document.getElementById('file-status').textContent), before,
          shown: await fresh.evaluate(() => document.body.innerText.includes('The CAD worker did not finish rebuilding the model within its limit for this model (60 s: 60 s plus 3 s per MiB of file text)'))};
        await fresh.close();
      }
      // an open shell in the solid list: no volume, and why it cannot be imported
      await tab.setInputFiles('#step-file', stepFile('box_missing_face.step'));
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {});
      result[`open_${lang}`] = await tab.evaluate(() => { const row = document.querySelector('#cad-step-solids tr[data-closed="false"]');
        return row ? {volume: row.cells[4].textContent, why: row.querySelector('.cad-step-open')?.textContent ?? null, pickable: !row.querySelector('input').disabled} : null; });
      await tab.click('#cad-step-cancel').catch(() => {}); await tab.waitForTimeout(300);
      await tab.screenshot({path: join(out, `si-import-${lang}.png`)});
      await tab.close();
    }
    check('SI STEP import says what it made: the new model and its bodies, or the model the solids went into',
      result.new_en === 'Imported 2 solids from two_solids.step into the new model two_solids: body3, body5. Each solid is one body; the file is kept in the model.'
      && result.new_ko === 'two_solids.step에서 솔리드 2개를 가져와 새 모델 two_solids을(를) 만들었습니다: body3, body5. 솔리드마다 바디 하나이고, 파일은 모델 안에 보관됩니다.'
      && /^Imported 1 solid from box_mm\.step into two_solids: body\d+\. Each solid is one body; the file is kept in the model\.$/.test(result.into_en ?? ''),
      result);
    check('SI an import whose replay the worker refuses shows the refusal, and Messages does not say the import was made',
      result.refused_en?.shown === true && result.refused_en.messages === result.refused_en.before && /^Choose a model to begin/.test(result.refused_en.before),
      result.refused_en);
    check('SI an open shell in the solid list shows no volume and says why it cannot be imported, in English and Korean',
      result.open_en?.volume === '—' && result.open_en?.pickable === false
      && result.open_en?.why === 'Open solid: the file gives a solid whose shell does not close: 4 free edges in 1 loop (60 mm), the largest gap 10 mm. Sewing cannot close it: its free edges do not pair up, as where a face is missing. Fix the part in its CAD program. It cannot be imported as it is.'
      && result.open_ko?.volume === '—' && result.open_ko?.why === '열린 솔리드: 파일이 준 솔리드의 셸이 닫히지 않습니다(자유 모서리 4개, 고리 1개 60 mm, 가장 큰 틈 10 mm). 꿰매서는 닫을 수 없습니다. 면이 빠진 경우처럼 자유 모서리가 짝을 이루지 않습니다. 원래 CAD 프로그램에서 부품을 고치세요. 이대로는 가져올 수 없습니다.',
      {open_en: result.open_en, open_ko: result.open_ko});
    // every column of the solid list inside the dialog, on a wide and a narrow window (a long schema line)
    const widths = {};
    for (const width of [1440, 700]) {
      const tab = await browser.newPage({viewport: {width, height: 900}});
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
      await tab.setInputFiles('#step-file', stepFile('nist/nist_ctc_05_asme1_rd.stp'));
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(300);
      widths[width] = await tab.evaluate(() => {
        const d = document.getElementById('cad-step-dialog'), t = document.getElementById('cad-step-solids'); if (!d || !t) return null;
        const r = d.getBoundingClientRect(), cs = getComputedStyle(d), inner = r.right - parseFloat(cs.paddingRight) - parseFloat(cs.borderRightWidth);
        return {dialog: Math.round(r.width), hidden: [...t.querySelectorAll('th')].filter(th => th.getBoundingClientRect().right > inner + 0.5).map(th => th.textContent),
          scrolls: d.scrollWidth > d.clientWidth};
      });
      await tab.screenshot({path: join(out, `si-dialog-${width}.png`)});
      await tab.close();
    }
    check('SI the STEP solid list shows all its columns inside the dialog at 1440 and 700 px wide',
      widths[1440]?.hidden.length === 0 && !widths[1440].scrolls && widths[700]?.hidden.length === 0 && !widths[700].scrolls && widths[700].dialog <= 700 - 32, widths);
  }

  // ---- SD: STEP import diagnostics in the solid list ----
  {
    const stepFile = name => new URL(`../../tests/simcase/data/cad_step/${name}`, import.meta.url).pathname;
    const listOf = async (lang, name) => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#step-file', stepFile(name));
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(300);
      const list = await tab.evaluate(() => {
        const d = document.getElementById('cad-step-dialog'); if (!d) return null;
        return {summary: d.querySelector('#cad-step-summary')?.textContent ?? null,
          rows: [...d.querySelectorAll('#cad-step-solids tr[data-solid]')].map(tr => ({key: tr.dataset.solid,
            status: tr.querySelector('.cad-step-status')?.dataset.status ?? null, word: tr.querySelector('.cad-step-status')?.textContent ?? null,
            notes: [...tr.querySelectorAll('.cad-step-notes li')].map(li => `${li.dataset.kind}:${li.dataset.severity}`),
            surfaces: tr.querySelector('.cad-step-surfaces')?.textContent ?? null})),
          parts: [...d.querySelectorAll('#cad-step-part-notes > li')].map(li => li.textContent),
          warnings: [...d.querySelectorAll('#cad-step-warnings li')].map(li => li.textContent),
          kernelText: /SmBrep|SMLib/.test(d.innerText), readerText: d.querySelectorAll('details.cad-step-reader').length};
      });
      await tab.locator('#cad-step-dialog').screenshot({path: join(out, `sd-${name.replace(/^.*\//, '').replace(/\.\w+$/, '')}-${lang}.png`)}).catch(() => {});
      await tab.close();
      return list;
    };
    const nist = await listOf('en', 'nist/nist_ctc_05_asme1_rd.stp'), nistKo = await listOf('ko', 'nist/nist_ctc_05_asme1_rd.stp');
    const repaired = await listOf('en', 'box_vertex_off.step'), grooved = await listOf('ko', 'grooved_two_bands.step');
    check('SD the STEP solid list sums up the file, marks each solid, explains a stated area by an open sheet, and words the repair, in English and Korean',
      nist?.summary === '2 solids · 1 can be imported · 1 open (1 surface model) · 47 faces split a surface with a neighbour'
      && JSON.stringify(nist.rows.map(r => [r.key, r.status, r.word, r.notes])) === JSON.stringify([
        ['6535@0', 'open', '✕ Open shell', ['sheet:info']], ['6534@0', 'ok', '✓ Ready', ['mergeable:info']]])
      && nist.parts.length === 1 && nist.parts[0].includes('The difference is the area of the open sheet #6535 (1612.9 mm²), which the file counts and the bodies leave out.')
      && nist.warnings.length === 0
      && nistKo?.summary === '솔리드 2개 · 가져올 수 있음 1개 · 열림 1개(곡면 모델 1개) · 이웃과 한 곡면을 나눈 면 47개'
      && nistKo.rows[0].word === '✕ 열린 셸' && nistKo.parts[0].includes('차이는 열린 면 #6535의 넓이(1612.9 mm²)로, 파일은 이를 세고 바디에서는 빠집니다.')
      && repaired?.summary === '1 solid · 0 can be imported · 1 may not import (it needs a repair not yet tried)' && repaired.rows[0].status === 'uncertain'
      && JSON.stringify(repaired.rows[0].notes) === JSON.stringify(['needs_repair:repair', 'measure_unreliable:check']) && repaired.kernelText === false && repaired.readerText === 1
      && grooved?.rows[0].surfaces === '평면 4, 원기둥 3' && JSON.stringify(grooved.rows[0].notes) === JSON.stringify(['bands_split:info', 'seams_added:info']),
      {nist, nistKo, repaired, grooved});
  }

  // ---- SR: refusals of the public STEP corpus ----
  {
    const stepFile = name => new URL(`../../tests/simcase/data/cad_step/${name}`, import.meta.url).pathname;
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const initial = await tab.evaluate(() => document.getElementById('file-status').textContent);
      await tab.setInputFiles('#step-file', stepFile('no_solid.step'));
      await tab.waitForFunction(s0 => document.getElementById('file-status').textContent !== s0, initial, {timeout: 60000}).catch(() => {});
      result[`empty_${lang}`] = await tab.evaluate(() => document.getElementById('file-status').textContent);
      // a model, then a mesh request the worker times out on
      await tab.setInputFiles('#step-file', stepFile('box_mm.step'));
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {});
      await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1500);
      await tab.route('**/api/model3d/cad/mesh', r => r.fulfill({status: 200, contentType: 'application/json',
        body: JSON.stringify({ok: false, code: 'CAD_WORKER', refused: 'The CAD worker took longer than 30 s', params: {reason: 'timeout'}})}));
      await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForFunction(() => (document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? '') !== '', null, {timeout: 60000}).catch(() => {});
      result[`mesh_${lang}`] = {status: await tab.evaluate(() => document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? ''),
        again: await tab.evaluate(() => !document.getElementById('cad-mesh-generate')?.disabled)};
      await tab.screenshot({path: join(out, `sr-${lang}.png`)});
      await tab.close();
    }
    check('SR corpus refusals say what to do: a file with no solid, and a worker timeout while meshing, in English and Korean',
      result.empty_en === 'The import cannot be made: the file holds no solid. It may hold only surfaces, wires, triangle meshes or annotations; export the part from its CAD program as a solid (a B-rep solid model). The last valid model is kept.'
      && result.empty_ko === '가져오기를 할 수 없습니다: 파일에 솔리드가 없습니다. 곡면, 선, 삼각형 메시나 주석만 담고 있을 수 있습니다. 원래 CAD 프로그램에서 부품을 솔리드(B-rep 솔리드 모델)로 내보내세요. 마지막으로 유효한 모델을 유지합니다.'
      && /^The CAD worker did not answer in time while preparing the faces for meshing \(it may take 60 s plus 3 s per MiB of file text\), so meshing was stopped\./.test(result.mesh_en?.status ?? '')
      && /Export a simpler version of the part from its CAD program \(fewer faces\)\. The model is unchanged\.$/.test(result.mesh_en.status) && result.mesh_en.again
      && /메시를 위해 면을 준비하는 동안 제때 답하지 않아\(60 s에 파일 텍스트 MiB당 3 s까지\)/.test(result.mesh_ko?.status ?? ''),
      result);
  }

  // ---- SG: IGES import ----
  {
    // the IGES files of the worker's cards (Python), written to the output folder
    let made = null;
    try {
      made = JSON.parse(execFileSync(process.env.PYTHON ?? 'python3', ['-c', [
        'import json, sys', 'from cad_iges_cards import assembly, box, sewn_box',
        'print(json.dumps({"box": box()[0], "inch": box(size=(2.0, 1.0, 0.5), units="in")[0], "sewn": sewn_box()[0],',
        '  "compressed": box(first_letter="C")[0], "scale": box(scale=2.0)[0], "mirror": box(rotation=((1, 0, 0), (0, 1, 0), (0, 0, -1)))[0],',
        '  "zeros": box(zeros=True)[0], "assembly": assembly()[0], "shift": box(vertex_shift=(0, (0.01, 0.0, 0.0)))[0]}))'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'}));
    } catch (e) { made = null; }
    const files = {};
    if (made) for (const [key, text] of Object.entries(made)) { files[key] = join(out, `sg-${key}.igs`); await writeFile(files[key], text); }
    const result = {cards: !!made};
    const listOf = async (tab, key) => {
      const initial = await tab.evaluate(() => document.getElementById('file-status').textContent);
      await tab.setInputFiles('#step-file', files[key]);
      const got = await Promise.race([tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).then(() => 'dialog'),
        tab.waitForFunction(s0 => document.getElementById('file-status').textContent !== s0, initial, {timeout: 60000}).then(() => 'status')]).catch(() => 'none');
      if (got !== 'dialog') return {status: await tab.evaluate(() => document.getElementById('file-status').textContent)};
      return tab.evaluate(() => { const d = document.getElementById('cad-step-dialog');
        return {title: d.querySelector('#cad-step-title').textContent, facts: d.querySelector('#cad-step-facts').textContent,
          units: d.querySelector('.cad-step-units')?.textContent ?? null, size: d.querySelector('#cad-step-solids tr[data-solid]')?.cells[6].textContent ?? null,
          notes: [...d.querySelectorAll('.cad-step-notes li')].map(li => li.dataset.kind),
          placements: [...d.querySelectorAll('#cad-step-solids tr[data-solid]')].map(tr => tr.cells[2].textContent),
          summary: d.querySelector('#cad-step-summary')?.textContent ?? null,
          uncertain: [...d.querySelectorAll('#cad-step-solids .cad-step-uncertain')].map(c => c.textContent), status: [...d.querySelectorAll('#cad-step-solids .cad-step-status')].map(c => c.textContent), warnings: [...d.querySelectorAll('#cad-step-warnings li')].map(li => li.textContent)}; });
    };
    for (const lang of made ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      r.inch = await listOf(tab, 'inch'); await tab.click('#cad-step-cancel').catch(() => {});
      r.sewn = await listOf(tab, 'sewn'); await tab.click('#cad-step-cancel').catch(() => {});
      if (lang === 'en') {
        r.zeros = await listOf(tab, 'zeros'); await tab.click('#cad-step-cancel').catch(() => {});
        r.assembly = await listOf(tab, 'assembly'); await tab.click('#cad-step-cancel').catch(() => {});
      }
      r.shift = await listOf(tab, 'shift'); await tab.click('#cad-step-cancel').catch(() => {});
      for (const key of ['compressed', 'scale', 'mirror']) r[key] = (await listOf(tab, key)).status ?? null;
      r.box = await listOf(tab, 'box');
      await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(2000);
      r.imported = await tab.evaluate(() => document.getElementById('file-status').textContent);
      if (lang === 'en') {
        await tab.click('#cad-mesh-generate').catch(() => {});
        await tab.waitForFunction(() => document.getElementById('cad-mesh-stats') || (document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? ''), null, {timeout: 120000}).catch(() => {});
        r.mesh = await tab.evaluate(() => document.getElementById('cad-mesh-stats')?.textContent ?? document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? '');
      }
      await tab.screenshot({path: join(out, `sg-${lang}.png`)});
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('SG IGES files list, import and mesh as STEP files do, with the unit read and the IGES refusals in words, in English and Korean',
      result.cards && en.box?.title === 'Import IGES' && /^sg-box\.igs · IGES · /.test(en.box.facts) && en.box.units === 'length unit read: mm, shown in mm'
      && en.inch?.units === 'length unit read: in, shown in mm' && en.inch.size === '50.8 × 25.4 × 12.7'
      // the unit is `unit`'s; the kernel's own units line is shown as the reader's text (the contract has no such warning)
      && JSON.stringify(en.inch.warnings) === '[]' && JSON.stringify(ko.inch?.warnings) === '[]'
      && JSON.stringify(en.sewn?.notes) === JSON.stringify(['translation_names'])
      && en.compressed === 'This file cannot be added: the file is IGES in the Compressed ASCII form, which this version does not read. Save it from its CAD program as IGES in the Fixed ASCII form (the usual one), or as STEP.'
      && en.scale === "The import cannot be made: the IGES file's model space scale is 2, so its lengths are not in the unit it states. Export it again with a model space scale of 1. The last valid model is kept."
      && /^The import cannot be made: the transformation of the solid mirrors it \(determinant -1; column lengths 1, 1, 1\)/.test(en.mirror ?? '')
      && en.imported === 'Imported 1 solid from sg-box.igs into the new model sg-box: body3. Each solid is one body; the file is kept in the model.'
      && /^Nodes \d+ · Tetrahedra \d+ · Volume 1,000 mm³/.test(en.mesh ?? '')
      && ko.box?.title === 'IGES 가져오기' && ko.inch?.units === '읽은 길이 단위: in, mm로 보임'
      && ko.compressed === '이 파일을 더할 수 없습니다: 이 파일은 압축 ASCII 형식의 IGES로, 이 버전은 읽지 못합니다. 원래 CAD 프로그램에서 고정 ASCII 형식(보통 형식)의 IGES나 STEP으로 저장하세요.'
      && /^sg-box\.igs에서 솔리드 1개를 가져와 새 모델 sg-box을\(를\) 만들었습니다: body3\./.test(ko.imported ?? ''),
      result.cards ? result : {cards: false, why: 'tests/simcase/cad_iges_cards.py (the worker\'s IGES cards) is not in this tree'});
    // cad_document_v16.md sections 3 and 4.6: a sequence number led by zeros is IGES too, and an assembly's
    // solids are placed along the file's own products (the translation's root is not shown)
    check('SG an IGES file numbered S0000001 lists as IGES, and an IGES assembly shows its solids under the file\'s products',
      result.cards && en.zeros?.title === 'Import IGES'
      && JSON.stringify(en.assembly?.placements) === JSON.stringify(['not in a product', 'Fixture › Plate [0.0]', 'Fixture › Peg [0.1]', 'Fixture › Peg [0.2]']),
      {zeros: en.zeros ?? null, assembly: en.assembly ?? null});
    // cad_document_v16.md section 4.5: a solid the kernel's check fails (a vertex 0.01 mm off its edges) is
    // listed with measure_reliable false; its volume and area show as uncertain, in English and Korean
    check('SG a solid whose measure the kernel does not vouch for shows its volume and area as uncertain, in English and Korean',
      result.cards && JSON.stringify(en.shift?.uncertain) === JSON.stringify(['uncertain (needs repair)', 'uncertain'])
      && JSON.stringify(en.shift.notes) === JSON.stringify(['needs_repair', 'measure_unreliable'])
      && en.shift.summary === '1 solid · 0 can be imported · 1 may not import (it needs a repair not yet tried)' && JSON.stringify(en.shift.status) === JSON.stringify(['⚠ May not import: it needs a repair that has not been tried'])
      && JSON.stringify(ko.shift?.uncertain) === JSON.stringify(['불확실(수리 필요)', '불확실'])
      && ko.shift.summary === '솔리드 1개 · 가져올 수 있음 0개 · 가져오지 못할 수 있음 1개(아직 해 보지 않은 수리가 필요함)' && JSON.stringify(ko.shift.status) === JSON.stringify(['⚠ 가져오지 못할 수 있음: 아직 해 보지 않은 수리가 필요함']),
      {en: en.shift ?? null, ko: ko.shift ?? null});
  }

  // ---- SO: version 16 sections 4.4 and 4.5, open entries, issues and presentation in the solid list ----
  {
    // box_mm.step with its top face lifted 0.05 mm (the worker's open-shell test), written to the output folder
    let lifted = null;
    try {
      lifted = execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import sys', 'from test_studio_cad_open_shells import lifted_top',
        'sys.stdout.write(lifted_top(open("data/cad_step/box_mm.step").read(), 0.05))'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'});
    } catch (e) { lifted = null; }
    const files = {nist01: new URL('../../tests/simcase/data/cad_step/nist/nist_ctc_01_asme1_rd.stp', import.meta.url).pathname};
    if (lifted) { files.lifted = join(out, 'so-lifted.step'); await writeFile(files.lifted, lifted); }
    const result = {made: !!lifted};
    for (const lang of lifted ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      for (const key of ['lifted', 'nist01']) {
        await tab.setInputFiles('#step-file', files[key]);
        await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
        r[key] = await tab.evaluate(() => { const d = document.getElementById('cad-step-dialog'); if (!d) return null;
          const tr = d.querySelector('#cad-step-solids tr[data-solid]');
          return {summary: d.querySelector('#cad-step-summary')?.textContent ?? null, open: tr?.querySelector('.cad-step-open')?.textContent ?? null,
            pickable: !tr?.querySelector('input')?.disabled, status: tr?.querySelector('.cad-step-status')?.textContent ?? null,
            shown: tr?.querySelector('.cad-step-presentation')?.textContent.trim() ?? null,
            swatch: tr?.querySelector('.cad-step-swatch') ? getComputedStyle(tr.querySelector('.cad-step-swatch')).backgroundColor : null,
            notes: [...(tr?.querySelectorAll('.cad-step-notes li') ?? [])].map(li => `${li.dataset.kind}:${li.dataset.severity}`),
            reader: [...(tr?.querySelectorAll('details.cad-step-reader') ?? [])].map(x => x.querySelector('summary').textContent),
            readerHidden: !/wind around their surface/.test(d.innerText)}; });
        if (key === 'nist01') {
          await tab.click('#cad-step-solids details.cad-step-reader summary').catch(() => {});
          r.opened = await tab.evaluate(() => /12 seam edges added to faces that wind around their surface/.test(document.getElementById('cad-step-dialog')?.innerText ?? ''));
        }
        await tab.locator('#cad-step-dialog').screenshot({path: join(out, `so-${key}-${lang}.png`)}).catch(() => {});
        await tab.click('#cad-step-cancel').catch(() => {});
      }
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('SO an open solid says what is missing and the estimated sewing gap; a repaired solid shows its colour, layer and reader text, in English and Korean',
      result.made && en.lifted?.summary === '1 solid · 1 can be imported (1 after a repair) · 1 open (1 open solid)' && en.lifted.pickable === false
      && en.lifted.open === 'Open solid: the file gives a solid whose shell does not close: 8 free edges in 2 loops (60 mm, 60 mm), the largest gap 0.05 mm. Sewing at a gap of about 0.05 mm looks likely to close it (an estimate). If it does not close, the import is refused. It cannot be imported as it is.'
      && ko.lifted?.summary === '솔리드 1개 · 가져올 수 있음 1개(1개는 수리한 뒤) · 열림 1개(열린 솔리드 1개)'
      && ko.lifted.open === '열린 솔리드: 파일이 준 솔리드의 셸이 닫히지 않습니다(자유 모서리 8개, 고리 2개 60 mm·60 mm, 가장 큰 틈 0.05 mm). 꿰매기 틈 약 0.05 mm로 닫힐 것으로 보입니다(추정). 닫히지 않으면 가져오기가 거부됩니다. 이대로는 가져올 수 없습니다.'
      && en.nist01?.summary === '1 solid · 1 can be imported · 1 repaired on import' && en.nist01.status === '⟳ Repaired on import'
      && en.nist01.shown === 'Colour #98aaaf · layer 1' && en.nist01.swatch === 'rgb(152, 170, 175)'
      && JSON.stringify(en.nist01.notes) === JSON.stringify(['seams_added:info']) && JSON.stringify(en.nist01.reader) === JSON.stringify(['The file reader\'s own words (English)'])
      && en.nist01.readerHidden === true && en.opened === true
      && ko.nist01?.status === '⟳ 가져올 때 복구' && ko.nist01.shown === '색 #98aaaf · 레이어 1' && JSON.stringify(ko.nist01.reader) === JSON.stringify(['파일 읽기의 원문(영어)']),
      result);
  }

  // ---- SA: version 16 sections 4.1 and 4.3, an import's name and colour from the file, kept on Replace… ----
  {
    const nist = new URL('../../tests/simcase/data/cad_step/nist/nist_ctc_01_asme1_rd.stp', import.meta.url).pathname;
    // the same file with the solid's colour (Medium Steel) made red
    const red = join(out, 'sa-red.stp');
    await writeFile(red, (await readFile(nist, 'utf8')).replace("COLOUR_RGB('Medium Steel',0.596063172350652,0.666666666666667,0.686259250782025)", "COLOUR_RGB('Medium Steel',1.,0.,0.)"));
    const download = async (tab, trigger) => {
      const done = tab.waitForEvent('download', {timeout: 60000});
      await trigger();
      const asked = await tab.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
      if (asked) await tab.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
      return readFile(await (await done).path(), 'utf8');
    };
    const importRow = tab => tab.evaluate(() => { const li = document.querySelector('li[data-kind="import"]'); if (!li) return null;
      const sw = li.querySelector('.cad-step-swatch');
      return {title: li.querySelector('span.cad-feature-title')?.textContent ?? null, swatch: sw ? getComputedStyle(sw).backgroundColor : null}; });
    const replaceWith = async (tab, path) => {
      await tab.setInputFiles('#cad-step-files input[data-replace-file]', path);
      await tab.waitForSelector('#cad-step-files .cad-step-files-kept', {timeout: 180000}).catch(() => {});
      return tab.evaluate(() => [...document.querySelectorAll('#cad-step-files .cad-step-files-kept, #cad-step-files .cad-step-files-filled')].map(p => p.textContent));
    };
    const result = {};
    const page2 = async lang => { const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800); return tab; };
    let tab = await page2('en');
    await tab.setInputFiles('#step-file', nist);
    await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
    await tab.click('#cad-step-import').catch(() => {});
    await tab.waitForSelector('li[data-kind="import"]', {timeout: 180000}).catch(() => {});
    result.imported = await importRow(tab);
    const session = await download(tab, async () => { await tab.click('#file-menu-button'); await tab.click('#menu-export'); await tab.click('#menu-export-session'); }).catch(() => null);
    const doc = session ? JSON.parse(session).document : null;
    result.saved = doc ? {version: doc.version, import: doc.commands.find(c => c.op === 'import')} : null;
    // a session is saved in the current document version (the page's own constant: 17 from version 17 on)
    result.current = await tab.evaluate(async () => (await import('/workspace-assets/workspace-cad-schema.mjs')).CAD_DOCUMENT_VERSION);
    result.kept_en = await replaceWith(tab, red);
    await tab.screenshot({path: join(out, 'sa-replaced-en.png')});
    await tab.close();
    // reopened from the saved session, in Korean, and replaced there too
    tab = await page2('ko');
    if (session) {
      await tab.setInputFiles('#session-file', {name: 'sa.json', mimeType: 'application/json', buffer: Buffer.from(session)});
      await tab.waitForSelector('li[data-kind="import"]', {timeout: 180000}).catch(() => {});
      result.reopened = await importRow(tab);
      result.kept_ko = await replaceWith(tab, red);
    }
    await tab.close();
    const color = result.saved?.import?.appearance?.color;
    check('SA an import takes the file\'s name and colour, shows them in the tree, keeps them on reopening, and on Replace… keeps its own and names the file\'s, in English and Korean',
      Number.isInteger(result.current) && result.saved?.version === result.current && result.saved.import?.name === 'nist_ctc_01_asme1_rd'
      && Array.isArray(color) && Math.abs(color[0] - 0.5960632) < 1e-6 && Math.abs(color[2] - 0.68625927) < 1e-6
      && /^import\d+ · body\d+ “nist_ctc_01_asme1_rd” from nist_ctc_01_asme1_rd\.stp · #101/.test(result.imported?.title ?? '') && result.imported.swatch === 'rgb(152, 170, 175)'
      && result.reopened?.title === result.imported.title.replace(/ from (\S+) · #/, ' · $1에서 · #') && result.reopened.swatch === 'rgb(152, 170, 175)'
      && result.kept_en?.length === 1 && new RegExp(`^The new file gives ${result.saved.import.id} the colour #ff0000; the model keeps its own \\(#98aaaf\\)\\. Rename or recolour it to take the file's\\.$`).test(result.kept_en[0])
      && result.kept_ko?.length === 1 && new RegExp(`^새 파일은 ${result.saved.import.id}에 색 #ff0000을\\(를\\) 줍니다\\. 모델은 자기 값\\(#98aaaf\\)을 지킵니다\\.`).test(result.kept_ko[0]),
      result);
  }

  // ---- GP: stage 8, two bodies 0.1 mm apart refused before meshing (the server's gap guard) ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const box = (id, x, w, p) => { const n = ['a', 'b', 'c', 'd'].map(s => p + s), xy = [[x, 0], [x + w, 0], [x + w, 10], [x, 10]];
      const l = [[p + '1', n[0], n[1]], [p + '2', n[1], n[2]], [p + '3', n[2], n[3]], [p + '4', n[3], n[0]]];
      return {op: 'sketch', id, plane: 'XY', points: n.map((id, i) => ({id, xy: xy[i]})), lines: l.map(([id, start, end]) => ({id, start, end})), arcs: [], circles: [],
        constraints: n.flatMap((q, i) => [k(q + 'x', 'coordinate', {point: q, axis: 'x', value: xy[i][0]}), k(q + 'y', 'coordinate', {point: q, axis: 'y', value: xy[i][1]})])}; };
    const extrude = (id, sketch, body) => ({op: 'extrude', id, sketch, body, operation: 'new', depth: 5, flip: false});
    // body3 ends at x = 20 and body6 starts at x = 20.1: at h 2 mm the limit is 0.2 mm
    const gapDoc = {format: 'openphysics-cad', version: 6, name: 'Gap', unit: 'mm', next_id: 100, workplanes: [],
      commands: [box('sketch1', 0, 20, 'a'), extrude('extrude2', 'sketch1', 'body3'), box('sketch4', 20.1, 10, 'b'), extrude('extrude5', 'sketch4', 'body6')],
      materials: [{id: 'mat8', name: 'Steel', thermal_conductivity: 10}], bodies: [{body: 'body3', material: 'mat8'}, {body: 'body6', material: 'mat8'}], interfaces: [],
      conditions: [{id: 'bc9', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []},
        {id: 'bc10', kind: 'fixed_temperature', kelvin: 320, faces: ['body6/extrude5/sketch4/side/b2'], unresolved: []}]};
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'gap.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: gapDoc}))});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      // the size this case is written for (h 2 mm): a document opened without a run chooses one from the part's size
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForFunction(() => (document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? '') !== '', null, {timeout: 240000}).catch(() => {});
      const pressed = () => tab.evaluate(() => [...document.querySelectorAll('#cad-face-list button[aria-pressed=true]')].map(b => b.dataset.face));
      const r = {status: await tab.evaluate(() => document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? ''),
        button: await tab.evaluate(() => document.getElementById('cad-mesh-refusal-faces')?.textContent ?? null), before: await pressed()};
      await tab.click('#cad-mesh-refusal-faces').catch(() => {}); await tab.waitForTimeout(500);
      r.after = await pressed();
      r.marked = await tab.evaluate(() => document.querySelector('#cad-boundaries p[role=status]')?.textContent ?? '');
      await tab.screenshot({path: join(out, `gp-${lang}.png`)});
      // the steady heat run meets the same refusal, with the same button beside it
      await tab.click('#cad-heat-run').catch(() => {});
      await tab.waitForSelector('#cad-heat-refusal-faces', {timeout: 240000}).catch(() => {});
      r.heat = await tab.evaluate(() => document.querySelector('#cad-heat > p[role=status]')?.textContent ?? '');
      r.heatButton = await tab.evaluate(() => document.getElementById('cad-heat-refusal-faces')?.textContent ?? null);
      result[lang] = r;
      await tab.close();
    }
    const faces = ['body3/extrude2/sketch1/side/a2', 'body6/extrude5/sketch4/side/b4'];
    const en = 'This model cannot be meshed: bodies body3 and body6 face each other 0.1 mm apart without touching (faces body3/extrude2/sketch1/side/a2, body6/extrude5/sketch4/side/b4, about 50 mm²), closer than the 0.2 mm this mesh size can resolve. Close the gap so that the faces touch, or use a target size below 1 mm so that the mesh resolves it. The model itself is valid; you can keep editing and saving it.';
    const ko = '이 모델의 메시를 만들 수 없습니다: 바디 body3와(과) body6이(가) 닿지 않은 채 0.1 mm 떨어져 마주 봅니다(면 body3/extrude2/sketch1/side/a2, body6/extrude5/sketch4/side/b4, 약 50 mm²). 이 메시 크기가 나눌 수 있는 0.2 mm보다 가깝습니다. 면이 닿도록 틈을 없애거나, 메시가 틈을 나눌 수 있게 목표 요소 크기를 1 mm보다 작게 하세요. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.';
    check('GP two bodies 0.1 mm apart: the mesh and heat refusals name the bodies, gap, faces and the two fixes, and select the two faces, in English and Korean',
      result.en?.status === en && result.en.button === 'Select the two faces' && result.en.before.length === 0
      && JSON.stringify(result.en.after) === JSON.stringify(faces) && /^2 faces · /.test(result.en.marked)
      && result.en.heat === en && result.en.heatButton === 'Select the two faces'
      && result.ko?.status === ko && result.ko.button === '두 면 선택' && JSON.stringify(result.ko.after) === JSON.stringify(faces)
      && result.ko.heat === ko && result.ko.heatButton === '두 면 선택',
      result);
  }

  // ---- SP: version 16 sections 4.4, 5 and 6, the clean-up and region forms before the worker has the features ----
  {
    let lifted = null;
    try {
      lifted = execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import sys', 'from test_studio_cad_open_shells import lifted_top',
        'sys.stdout.write(lifted_top(open("data/cad_step/box_mm.step").read(), 0.05))'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'});
    } catch (e) { lifted = null; }
    const result = {made: !!lifted};
    const two = {format: 'openphysics-cad', version: 16, name: 'Prep', unit: 'mm', next_id: 20, workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'p1', xy: [0, 0]}, {id: 'p2', xy: [10, 0]}, {id: 'p3', xy: [10, 10]}, {id: 'p4', xy: [0, 10]}],
        lines: [{id: 'l1', start: 'p1', end: 'p2'}, {id: 'l2', start: 'p2', end: 'p3'}, {id: 'l3', start: 'p3', end: 'p4'}, {id: 'l4', start: 'p4', end: 'p1'}], arcs: [], circles: [],
        constraints: ['p1', 'p2', 'p3', 'p4'].flatMap((p, i) => [{id: `c${i}x`, kind: 'coordinate', point: p, axis: 'x', value: [0, 10, 10, 0][i]}, {id: `c${i}y`, kind: 'coordinate', point: p, axis: 'y', value: [0, 0, 10, 10][i]}])},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      files: [], materials: [], bodies: [], interfaces: [], conditions: [], studies: []};
    for (const lang of lifted ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      // the import dialog's offer for an open solid the listing estimates sewing closes
      const file = join(out, 'sp-lifted.step'); await writeFile(file, lifted);
      await tab.setInputFiles('#step-file', file);
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
      r.offer = await tab.evaluate(() => { const b = document.querySelector('.cad-step-repair'); const pick = document.querySelector('#cad-step-solids tr[data-solid] input[type=checkbox]:not(.cad-step-repair)');
        return {text: b?.closest('label')?.textContent ?? null, pickDisabled: pick?.disabled ?? null, importDisabled: document.getElementById('cad-step-import')?.disabled ?? null}; });
      await tab.click('.cad-step-repair').catch(() => {});
      r.ticked = await tab.evaluate(() => { const pick = document.querySelector('#cad-step-solids tr[data-solid] input[type=checkbox]:not(.cad-step-repair)');
        return {pickChecked: pick?.checked ?? null, importDisabled: document.getElementById('cad-step-import')?.disabled ?? null}; });
      await tab.click('#cad-step-cancel').catch(() => {});
      // the editor of a version 16 model: the sizes proposed from the mesh size (2 mm), and each kind's fields
      await tab.setInputFiles('#session-file', {name: 'prep.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: two}))});
      await tab.waitForSelector('#cad-prep-editor', {timeout: 120000}).catch(() => {});
      // the size this case is written for: a document opened without a run chooses one from the part's size
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {}); await tab.waitForTimeout(800);
      r.editor = await tab.evaluate(() => ({sizes: ['holes', 'fillets', 'chamfers'].map(k => document.getElementById(`cad-defeature-${k}`)?.value ?? null),
        hint: document.getElementById('cad-defeature-hint')?.textContent ?? null, kinds: [...(document.getElementById('cad-prep-kind')?.options ?? [])].map(o => o.textContent)}));
      await tab.selectOption('#cad-prep-kind', 'enclosure').catch(() => {});
      r.enclosure = await tab.evaluate(() => ({shown: !document.querySelector('#cad-prep-editor [data-kind=enclosure]')?.hidden, bodyRow: !document.getElementById('cad-prep-body')?.closest('p')?.hidden}));
      // a form that cannot make a command is refused in words before anything is built
      await tab.selectOption('#cad-prep-kind', 'repair').catch(() => {});
      await tab.fill('#cad-repair-gap', '2').catch(() => {}); await tab.dispatchEvent('#cad-repair-gap', 'change').catch(() => {});
      await tab.click('#cad-prep-preview').catch(() => {});
      r.gapNote = await tab.evaluate(() => document.getElementById('cad-prep-note')?.textContent ?? null);
      // a valid repair is previewed by its replay: this worker reads the command and does not build it yet, so the
      // bar shows that refusal and Apply stays off
      await tab.fill('#cad-repair-gap', '0.05').catch(() => {}); await tab.dispatchEvent('#cad-repair-gap', 'change').catch(() => {});
      await tab.click('#cad-prep-preview').catch(() => {});
      await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 120000}).catch(() => {});
      r.preview = await tab.evaluate(() => ({state: document.getElementById('cad-preview-bar')?.dataset.state ?? null,
        text: document.getElementById('cad-preview-text')?.textContent ?? null, apply: document.getElementById('cad-preview-apply')?.disabled ?? null,
        report: [...document.querySelectorAll('#cad-prep-repair li')].map(li => li.textContent)}));
      await tab.click('#cad-preview-cancel').catch(() => {});
      await tab.locator('#cad-prep-editor').screenshot({path: join(out, `sp-editor-${lang}.png`)}).catch(() => {});
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('SP an open solid offers an import with a repair at the estimated gap; the clean-up editor proposes 0.05 h, refuses a gap above 1 mm in words and previews a repair the worker does not build yet (Apply off), in English and Korean',
      result.made && en.offer?.text === ' Import with a repair at a sewing gap of about 0.05 mm (an estimate; if the shell does not close, the import is refused)'
      && en.offer.pickDisabled === true && en.offer.importDisabled === true && en.ticked?.pickChecked === true && en.ticked.importDisabled === false
      && ko.offer?.text === ' 틈 약 0.05 mm로 꿰매는 수리와 함께 가져오기(추정값이며, 셸이 닫히지 않으면 가져오기가 거부됩니다)'
      && JSON.stringify(en.editor?.sizes) === JSON.stringify(['0.1', '0.1', '0.1']) && /^Proposed: 0\.05 × the mesh size 2 mm\./.test(en.editor.hint ?? '')
      && JSON.stringify(en.editor.kinds) === JSON.stringify(['Remove small features', 'Repair', 'Enclosure', 'Cavity'])
      && JSON.stringify(ko.editor?.kinds) === JSON.stringify(['작은 형상 지우기', '수리', '둘러싼 영역', '빈 공간'])
      && en.enclosure?.shown === true && en.enclosure.bodyRow === false
      && en.gapNote === 'The sewing gap must be more than 0 and at most 1 mm.' && ko.gapNote === '꿰매기 틈은 0보다 크고 1 mm 이하여야 합니다.'
      // a worker that reads repair and does not build it refuses it by name (Apply off); one that builds it repairs the
      // closed box with nothing to do (Apply on, no confirmation needed)
      && (en.preview?.state === 'refused'
        ? en.preview.apply === true && /^This CAD worker does not build repair features yet/.test(en.preview.text ?? '')
          && ko.preview?.state === 'refused' && /^이 CAD 작업기는 아직 repair 형상을 만들지 않습니다/.test(ko.preview.text ?? '')
        : en.preview?.state === 'shown' && en.preview.apply === false && /^Nothing to repair: the body was closed and valid\./.test(en.preview.report?.[0] ?? '')
          && ko.preview?.state === 'shown' && /^고칠 것이 없습니다\./.test(ko.preview.report?.[0] ?? '')),

      result);
  }

  // ---- SQ: version 16 section 5.1 with a worker that builds repair: import with repair, edit, preview, apply, undo ----
  {
    const stepFile = name => new URL(`../../tests/simcase/data/cad_step/${name}`, import.meta.url).pathname;
    const result = {};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    const tree = () => tab.evaluate(() => [...document.querySelectorAll('li[data-kind="import"] > span.cad-feature-title, li[data-kind="repair"] > span.cad-feature-title')].map(s => s.textContent));
    const measure = () => tab.evaluate(() => document.getElementById('cad-measure')?.textContent ?? null);
    const settle = async () => { await tab.waitForTimeout(400); await tab.waitForFunction(() => !document.querySelector('#cad-preview-bar[data-state=pending]'), null, {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(600); };
    // a surface model is offered no repair
    await tab.setInputFiles('#step-file', stepFile('nist/nist_ctc_05_asme1_rd.stp'));
    await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
    result.surfaceOffers = await tab.evaluate(() => document.querySelectorAll('tr[data-solid="6535@0"] .cad-step-repair').length);
    await tab.click('#cad-step-cancel').catch(() => {});
    // the box without its top, imported into an open version 16 model: covered by a new flat face as it is imported,
    // in one history entry
    const held = {format: 'openphysics-cad', version: 16, name: 'Held', unit: 'mm', next_id: 10, workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'p1', xy: [30, 0]}, {id: 'p2', xy: [40, 0]}, {id: 'p3', xy: [40, 10]}, {id: 'p4', xy: [30, 10]}],
        lines: [{id: 'l1', start: 'p1', end: 'p2'}, {id: 'l2', start: 'p2', end: 'p3'}, {id: 'l3', start: 'p3', end: 'p4'}, {id: 'l4', start: 'p4', end: 'p1'}], arcs: [], circles: [],
        constraints: ['p1', 'p2', 'p3', 'p4'].flatMap((p, i) => [{id: `c${i}x`, kind: 'coordinate', point: p, axis: 'x', value: [30, 40, 40, 30][i]}, {id: `c${i}y`, kind: 'coordinate', point: p, axis: 'y', value: [0, 0, 10, 10][i]}])},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      files: [], materials: [], bodies: [], interfaces: [], conditions: [], studies: []};
    await tab.setInputFiles('#session-file', {name: 'held.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: held}))});
    await tab.waitForSelector('#cad-prep-editor', {timeout: 120000}).catch(() => {});
    await tab.setInputFiles('#step-file', stepFile('box_missing_face.step'));
    await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
    result.offer = await tab.evaluate(() => document.querySelector('.cad-step-repair')?.closest('label')?.textContent ?? null);
    await tab.click('.cad-step-repair').catch(() => {});
    await tab.click('#cad-step-import').catch(() => {});
    await tab.waitForSelector('li[data-kind="repair"]', {timeout: 180000}).catch(() => {});
    await settle();
    result.imported = {tree: await tree(), measure: await measure(), undo: await tab.getAttribute('#undo-edit', 'title').catch(() => null)};
    // the repair's gap edited in the tree: Preview, then the bar's Apply
    const form = 'li[data-kind="repair"] form.cad-feature-params';
    result.form = await tab.evaluate(f => { const x = document.querySelector(f); return x ? {previewOnly: x.dataset.previewOnly, buttons: [...x.querySelectorAll('button')].map(b => b.textContent)} : null; }, form);
    await tab.fill(`${form} input[type=number]`, '0.02').catch(() => {});
    await tab.click(`${form} .cad-feature-preview`).catch(() => {});
    await tab.waitForSelector('#cad-preview-bar[data-state=shown]', {timeout: 180000}).catch(() => {});
    result.editPreview = await tab.evaluate(() => ({bar: document.getElementById('cad-preview-bar')?.dataset.state ?? null, apply: document.getElementById('cad-preview-apply')?.disabled ?? null,
      measures: document.getElementById('cad-prep-measures')?.textContent ?? null, report: [...document.querySelectorAll('#cad-prep-repair li')].map(li => li.textContent)}));
    await tab.click('#cad-preview-apply').catch(() => {}); await settle();
    result.edited = await tree();
    await tab.click('#undo-edit').catch(() => {}); await settle();
    result.undone = await tree();
    // a second repair from the editor: the body needs nothing, which the bar says; Apply needs no confirmation
    await tab.selectOption('#cad-prep-kind', 'repair').catch(() => {});
    await tab.fill('#cad-repair-gap', '0.01').catch(() => {}); await tab.dispatchEvent('#cad-repair-gap', 'change').catch(() => {});
    await tab.click('#cad-prep-preview').catch(() => {});
    await tab.waitForSelector('#cad-preview-bar[data-state=shown]', {timeout: 180000}).catch(() => {});
    result.nothing = await tab.evaluate(() => ({report: [...document.querySelectorAll('#cad-prep-repair li')].map(li => li.textContent), confirm: !!document.getElementById('cad-prep-confirm'),
      apply: document.getElementById('cad-preview-apply')?.disabled ?? null}));
    await tab.click('#cad-preview-apply').catch(() => {}); await settle();
    result.added = await tree();
    await tab.click('#undo-edit').catch(() => {}); await settle();
    result.addUndone = await tree();
    // one Undo more removes the import with its repair
    await tab.click('#undo-edit').catch(() => {}); await settle();
    result.importUndone = await tree();
    await tab.screenshot({path: join(out, 'sq-repair.png')});
    await tab.close();
    // the box with its top lifted 0.05 mm, repaired at the listing's estimate: the walls are extended up to the lid, so
    // the box is imported closed exactly (10 x 20 x 5.05 mm) and the tree says the tolerance did not grow
    let lifted = null;
    try {
      lifted = execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import sys', 'from test_studio_cad_open_shells import lifted_top',
        'sys.stdout.write(lifted_top(open("data/cad_step/box_mm.step").read(), 0.05))'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'});
    } catch (e) { lifted = null; }
    if (lifted) for (const lang of ['en', 'ko']) {
      const t2 = await browser.newPage({viewport: {width: 1440, height: 900}});
      t2.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      t2.on('pageerror', e => errors.push(String(e)));
      await t2.goto(base + `/workspace?fresh=1&lang=${lang}`); await t2.waitForTimeout(800);
      const file = join(out, 'sq-lifted.step'); await writeFile(file, lifted);
      const initial = await t2.evaluate(() => document.getElementById('file-status').textContent);
      await t2.setInputFiles('#step-file', file);
      await t2.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
      await t2.click('.cad-step-repair').catch(() => {});
      await t2.click('#cad-step-import').catch(() => {});
      await t2.waitForFunction(s0 => document.getElementById('file-status').textContent !== s0, initial, {timeout: 180000}).catch(() => {});
      await t2.waitForTimeout(1500);
      await t2.waitForSelector('li[data-kind="repair"] ul.cad-repair-report', {timeout: 60000}).catch(() => {});
      result[`sewn_${lang}`] = await t2.evaluate(() => ({tree: [...document.querySelectorAll('#cad-feature-tree li[data-kind] > span.cad-feature-title')].map(s => s.textContent),
        report: [...document.querySelectorAll('li[data-kind="repair"] ul.cad-repair-report li')].map(li => li.textContent),
        measure: document.getElementById('cad-measure')?.textContent ?? null}));
      await t2.close();
    }
    check('SQ repair on the worker: no offer for a surface model; a missing face covered as imported, in one entry; an edit previewed, applied and undone; a repair that needs nothing says so; the lifted box repaired at its estimate is closed exactly, which the tree says',
      result.surfaceOffers === 0
      && result.offer === ' Import with a repair that covers its missing face with a new flat face (if the shell does not close, the import is refused)'
      && result.imported.tree.length === 2 && /^import\d+ · body\d+ “box” from box_missing_face\.step/.test(result.imported.tree[0]) && /^Undo: Import a solid from box_missing_face\.step/.test(result.imported.undo ?? '')
      && /^repair\d+ · repair body\d+ · gaps up to 0\.01 mm · holes patched$/.test(result.imported.tree[1]) && /Faces 12 · Volume 1,500 mm³/.test(result.imported.measure ?? '')
      && result.form?.previewOnly === 'true' && !result.form.buttons.includes('Apply') && result.form.buttons.includes('Preview')
      && result.editPreview?.bar === 'shown' && result.editPreview.apply === false
      && /^repair\d+ · repair body\d+ · gaps up to 0\.02 mm · holes patched$/.test(result.edited?.[1] ?? '')
      && /gaps up to 0\.01 mm/.test(result.undone?.[1] ?? '')
      && result.nothing?.report?.[0]?.startsWith('Nothing to repair: the body was closed and valid.') && result.nothing.confirm === false && result.nothing.apply === false
      && result.added?.length === 3 && result.addUndone?.length === 2 && result.importUndone?.length === 0
      && result.sewn_en?.tree?.length === 2 && /^repair\d+ · repair body3 · gaps up to 0\.05 mm$/.test(result.sewn_en.tree[1])
      && result.sewn_en.report[0] === 'Closed exactly: the faces beside each gap were extended on their own surfaces until they met, and the tolerance did not grow.' && !result.sewn_en.report.some(l => /tolerance where it was sewn/.test(l))
      && /Volume 1,010 mm³/.test(result.sewn_en.measure ?? '')
      && result.sewn_ko?.report?.[0] === '정확히 닫았습니다. 틈 옆의 면을 제 곡면 위로 늘려 서로 만나게 했고, 공차는 커지지 않았습니다.',
      result);
  }

  // ---- SX: version 16 sections 5.1, 5.2, 6.1 and 6.2 on a worker that builds all four: defeature groups with Keep and
  // a confirmation, the groups the kernel cannot remove kept in the same preview, an enclosure, a cavity of a counted void and
  // a repair whose sewn tolerance grew ----
  {
    const made = {};
    try {
      execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import json, sys, copy', 'sys.path[:0] = [".", "../_support"]',
        'import test_studio_cad_defeature as D, cad_enclosure_docs as E', 'from simcase.studio import cad_replay',
        'from test_studio_cad_v16_repair import inset_top, inset_lifted_top',
        'out = {}', 'out["plate"] = D.plate()[0]',
        'd, n = D.plate(holes=[(10, 10, 2, "through"), (20, 20, 4, "through")], fillets=[], chamfers=[], extra=[{"op": "chamfer", "id": "chamfer40", "body": "body3", "distance": 0.5, "edges": [{"id": "e41", "faces": ["body3/hole13/sketch12/wall/p12", "body3/extrude2/sketch1/end"]}]}])',
        'd["next_id"] = 60', 'out["failed"] = d',
        'out["cube"] = cad_replay.upgrade(E.doc([E.rect("s1", "XY", 0, 0, 10, 10, "A"), E.ext("e2", "s1", "body3", "new", 10)]))["document"]',
        'out["hollow"] = cad_replay.upgrade(E.box_in_box_boolean())["document"]',
        'import cad_worker', 'from test_studio_cad_v16_repair import listed',
        'text = inset_top(open("data/cad_step/box_mm.step").read(), 0.05)', 'solid = listed(cad_worker.worker_path(), text)',
        'sha, size = cad_replay.text_digest(text)',
        'inset = cad_replay.upgrade({"format": "openphysics-cad", "version": 9, "name": "Inset", "unit": "mm", "next_id": 5, "files": [{"id": "file1", "name": "inset.step", "sha256": sha, "bytes": size, "text": text}], "workplanes": [], "commands": [{"op": "import", "id": "import2", "file": "file1", "body": "body3", "item": solid["item"], "occurrence": solid["occurrence"]}], "materials": [], "bodies": [], "interfaces": [], "conditions": []})["document"]',
        'inset["commands"].append({"op": "repair", "id": "repair4", "body": "body3", "gap_mm": 0.11})', 'inset["next_id"] = 5',
        'out["inset"] = inset', 'out["insetText"] = text',
        'both = copy.deepcopy(inset)', 'bt = inset_lifted_top(open("data/cad_step/box_mm.step").read(), 0.05, 0.02)', 'bs = listed(cad_worker.worker_path(), bt)',
        'sha2, size2 = cad_replay.text_digest(bt)',
        'both["files"] = [{"id": "file1", "name": "inset_lifted.step", "sha256": sha2, "bytes": size2, "text": bt}]',
        'both["commands"][0].update(item=bs["item"], occurrence=bs["occurrence"])', 'both["commands"][1]["gap_mm"] = 0.12',
        'out["both"] = both',
        'json.dump(out, sys.stdout)'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8', env: {...process.env, PYTHONPATH: process.env.PYTHONPATH ?? ''}})
        .split('\n').filter(Boolean).slice(-1).forEach(line => Object.assign(made, JSON.parse(line)));
    } catch (e) { made.error = String(e).slice(0, 400); }
    const result = {made: Object.keys(made).filter(k => k !== 'error'), error: made.error ?? null};
    const asked = [];
    const open = async (tab, name, document, overEdit = false) => {
      await tab.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document}))});
      // a file opened over an edited model asks first, and opening without saving answers it; then this file's own model is waited for
      const ask = overEdit && await tab.waitForSelector('#leave-confirm[open]', {timeout: 15000}).then(() => true, () => false);
      if (ask) await tab.locator('#leave-confirm[open] #leave-go').click();
      if (overEdit) asked.push(ask);
      await tab.waitForFunction(file => (document.querySelector('#file-status')?.textContent ?? '').includes(file), `${name}.json`, {timeout: 30000}).catch(() => {});
      await tab.waitForSelector('#cad-prep-editor', {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(1500);
    };
    const set = async (tab, sel, v) => { await tab.fill(sel, v).catch(() => {}); await tab.dispatchEvent(sel, 'change').catch(() => {}); };
    const preview = async (tab, click = '#cad-prep-preview') => {
      await tab.evaluate(() => { const b = document.getElementById('cad-preview-bar'); if (b) b.dataset.state = 'pending'; });
      await tab.click(click).catch(() => {});
      await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 90000}).catch(() => {});
      await tab.waitForTimeout(500);
      return tab.evaluate(() => ({state: document.getElementById('cad-preview-bar')?.dataset.state ?? null,
        text: document.getElementById('cad-preview-text')?.textContent ?? null, apply: document.getElementById('cad-preview-apply')?.disabled ?? null,
        measures: document.getElementById('cad-prep-measures')?.textContent ?? null, summary: document.getElementById('cad-prep-groups-summary')?.textContent ?? null,
        groups: [...document.querySelectorAll('#cad-prep-groups li')].map(li => li.textContent), confirm: !!document.getElementById('cad-prep-confirm'),
        failed: [...document.querySelectorAll('#cad-prep-failed li, #cad-prep-failed p')].map(li => li.textContent),
        keepFailed: document.getElementById('cad-prep-keep-failed')?.textContent ?? null,
        keptNote: [...document.querySelectorAll('#cad-prep-kept-failed p, #cad-prep-kept-failed li')].map(x => x.textContent),
        report: [...document.querySelectorAll('#cad-prep-repair li')].map(li => li.textContent)}));
    };
    const rows = tab => tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind] > span.cad-feature-title')].map(s => s.textContent));
    const settle = async tab => { await tab.waitForTimeout(400); await tab.waitForFunction(() => !document.querySelector('#cad-preview-bar[data-state=pending]'), null, {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(800); };
    for (const lang of made.plate ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      // defeature of the plate: holes to 4 mm, fillets and chamfers to 1.5 mm
      await open(tab, 'plate', made.plate);
      await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {});
      await set(tab, '#cad-defeature-holes', '4'); await set(tab, '#cad-defeature-fillets', '1.5'); await set(tab, '#cad-defeature-chamfers', '1.5');
      r.defeature = await preview(tab);
      // Keep the first group and preview again
      await tab.evaluate(() => { const b = document.getElementById('cad-preview-bar'); if (b) b.dataset.state = 'pending'; });
      await tab.click('#cad-prep-groups li:first-child input[type=checkbox]').catch(() => {});
      await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 180000}).catch(() => {});
      await tab.waitForTimeout(500);
      r.kept = await tab.evaluate(() => ({summary: document.getElementById('cad-prep-groups-summary')?.textContent ?? null,
        kept: [...document.querySelectorAll('#cad-prep-groups li')].map(li => li.dataset.kept), apply: document.getElementById('cad-preview-apply')?.disabled ?? null}));
      await tab.click('#cad-prep-confirm').catch(() => {});
      r.confirmed = await tab.evaluate(() => document.getElementById('cad-preview-apply')?.disabled ?? null);
      await tab.click('#cad-preview-apply').catch(() => {}); await settle(tab);
      r.applied = await rows(tab);
      await tab.screenshot({path: join(out, `sx-defeature-${lang}.png`)});
      // a hole whose wall the kernel cannot remove alone: kept in the same preview, in one step, and named under it
      await open(tab, 'failed', made.failed, true);
      await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {});
      await set(tab, '#cad-defeature-holes', '5'); await set(tab, '#cad-defeature-fillets', ''); await set(tab, '#cad-defeature-chamfers', '');
      r.failed = r.keptFailed = await preview(tab);
      await tab.locator('#cad-preview-bar').screenshot({path: join(out, `sx-failed-${lang}.png`)}).catch(() => {});
      await tab.click('#cad-prep-confirm').catch(() => {});
      await tab.click('#cad-preview-apply').catch(() => {}); await settle(tab);
      r.failedApplied = await rows(tab);
      // a box enclosure 5 mm around the cube
      await open(tab, 'cube', made.cube, true);
      await tab.selectOption('#cad-prep-kind', 'enclosure').catch(() => {});
      await tab.selectOption('#cad-enclosure-shape', 'box').catch(() => {});
      await set(tab, '#cad-enclosure-margin', '5');
      r.enclosure = await preview(tab);
      await tab.click('#cad-prep-confirm').catch(() => {});
      await tab.click('#cad-preview-apply').catch(() => {}); await settle(tab);
      r.enclosureApplied = await rows(tab);
      // the cavity of the box with a cube-shaped void
      await open(tab, 'hollow', made.hollow, true);
      await tab.selectOption('#cad-prep-kind', 'cavity').catch(() => {});
      await tab.selectOption('#cad-cavity-from', 'body3').catch(() => {});
      await tab.dispatchEvent('#cad-cavity-from', 'change').catch(() => {});
      r.voids = await tab.evaluate(() => document.getElementById('cad-cavity-voids')?.textContent ?? null);
      r.cavity = await preview(tab);
      await tab.click('#cad-prep-confirm').catch(() => {});
      await tab.click('#cad-preview-apply').catch(() => {}); await settle(tab);
      r.cavityApplied = await rows(tab);
      await tab.close();
    }
    // the box whose top is inset 0.05 mm, imported and repaired at 0.11 mm: closed exactly by extending the top, which
    // the tree says, and so does a preview of the gap edited to 0.12 mm; the same file imported through the dialog's
    // offer, at the listing's estimate, imports; the lid both inset and lifted, repaired at 0.12 mm, is sewn by the
    // kernel with the tolerance excused (Q14), which the tree says
    if (made.inset) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
      const report = () => tab.evaluate(() => [...document.querySelectorAll('li[data-kind="repair"] ul.cad-repair-report li')].map(li => li.textContent));
      await open(tab, 'inset', made.inset);
      await tab.waitForSelector('li[data-kind="repair"] ul.cad-repair-report', {timeout: 120000}).catch(() => {});
      result.insetTree = await report();
      const form = 'li[data-kind="repair"] form.cad-feature-params';
      await tab.fill(`${form} input[type=number]`, '0.12').catch(() => {});
      result.insetPreview = await preview(tab, `${form} .cad-feature-preview`);
      await tab.screenshot({path: join(out, 'sx-inset.png')});
      await tab.click('#cad-preview-cancel').catch(() => {});
      await open(tab, 'both', made.both);
      await tab.waitForSelector('li[data-kind="repair"] ul.cad-repair-report', {timeout: 120000}).catch(() => {});
      result.bothTree = await report();
      await tab.close();
      const t2 = await browser.newPage({viewport: {width: 1440, height: 900}});
      t2.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      t2.on('pageerror', e => errors.push(String(e)));
      await t2.goto(base + '/workspace?fresh=1&lang=ko'); await t2.waitForTimeout(800);
      const file = join(out, 'sx-inset.step'); await writeFile(file, made.insetText);
      await t2.setInputFiles('#step-file', file);
      await t2.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
      result.offer = await t2.evaluate(() => document.querySelector('.cad-step-repair')?.closest('label')?.textContent ?? null);
      await t2.click('.cad-step-repair').catch(() => {});
      await t2.click('#cad-step-import').catch(() => {});
      await t2.waitForSelector('li[data-kind="repair"] ul.cad-repair-report', {timeout: 180000}).catch(() => {});
      result.offerTree = await t2.evaluate(() => ({rows: [...document.querySelectorAll('#cad-feature-tree li[data-kind] > span.cad-feature-title')].map(s => s.textContent),
        report: [...document.querySelectorAll('li[data-kind="repair"] ul.cad-repair-report li')].map(li => li.textContent)}));
      await t2.close();
    }
    check('SX files opened over the edited plate and cube ask first, and opening without saving opens them, in English and Korean', asked.length === 6 && asked.every(Boolean), asked);
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('SX on the worker with all four: defeature groups with Keep and a confirmation, the groups the kernel cannot remove kept in the same preview, an enclosure, a cavity of a counted void, a repair closed exactly by extending a face (also from the import offer at the listing\'s estimate), and one sewn with its tolerance excused',
      en.defeature?.state === 'shown' && /^5 groups found · 5 removed · 0 kept$/.test(en.defeature.summary ?? '') && en.defeature.confirm === true && en.defeature.apply === true
      && /^body3 · Volume [\d,.]+ → [\d,.]+ mm³/.test(en.defeature.measures ?? '')
      && /^5 groups found · 4 removed · 1 kept$/.test(en.kept?.summary ?? '') && en.confirmed === false
      && en.applied?.some(t => /^defeature\d+/.test(t))
      && en.failed?.state === 'shown' && en.failed.keepFailed === null
      && en.failed.keptNote?.[0] === 'The CAD kernel cannot remove 1 group, so this preview keeps it; Apply records the clean-up with it kept.' && /^\S+ \d+ · /.test(en.failed.keptNote[1] ?? '')
      && ko.failed?.keptNote?.[0] === 'CAD 커널이 지울 수 없는 묶음 1개를 이 미리보기는 남깁니다. 적용하면 그 묶음을 남긴 채 정리를 기록합니다.'
      && en.keptFailed?.state === 'shown' && /^2 groups found · 1 removed · 1 kept$/.test(en.keptFailed.summary ?? '') && en.failedApplied?.some(t => /^defeature\d+/.test(t))
      && en.enclosure?.state === 'shown' && /Volume 7000 mm³/.test(en.enclosure.measures ?? '') && en.enclosureApplied?.some(t => /^enclosure\d+/.test(t))
      && en.voids === 'of 1' && ko.voids === '(1개 중)'
      && en.cavity?.state === 'shown' && /Volume 1000 mm³/.test(en.cavity.measures ?? '') && en.cavityApplied?.some(t => /^cavity\d+/.test(t))
      && result.insetTree?.[0] === 'Closed exactly: the faces beside each gap were extended on their own surfaces until they met, and the tolerance did not grow.' && !result.insetTree.some(l => /tolerance where it was sewn/.test(l))
      && result.insetPreview?.state === 'shown' && result.insetPreview.report[0] === 'Closed exactly: the faces beside each gap were extended on their own surfaces until they met, and the tolerance did not grow.'
      && result.bothTree?.some(l => /^The tolerance where it was sewn grew to 0\.14\d* mm\.$/.test(l)) && !result.bothTree.some(l => /^Closed exactly/.test(l))
      && /0\.0707\d* mm/.test(result.offer ?? '') && result.offerTree?.rows?.length === 2 && result.offerTree.report[0] === '정확히 닫았습니다. 틈 옆의 면을 제 곡면 위로 늘려 서로 만나게 했고, 공차는 커지지 않았습니다.',
      result);
  }

  // ---- LT: long CAD requests, shown with their seconds and limit, and stopped with the model unchanged ----
  {
    const box = new URL('../../tests/simcase/data/cad_step/box_mm.step', import.meta.url).pathname;
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      const hold = async route => { await tab.route(`**${route}`, async x => { await new Promise(w => setTimeout(w, 6000)); await x.continue().catch(() => {}); }); };
      const bar = async () => { await tab.waitForSelector('#cad-task:not([hidden])', {timeout: 5000}).catch(() => {}); await tab.waitForTimeout(1300);
        return tab.evaluate(() => document.getElementById('cad-task')?.hidden === false ? document.getElementById('cad-task-text').textContent : null); };
      const stop = async () => { await tab.click('#cad-task-stop').catch(() => {}); await tab.waitForTimeout(800); };
      const tree = () => tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind] > span.cad-feature-title')].map(s => s.textContent));
      // the solid list waits; Stop: nothing imported
      await hold('/api/model3d/cad/step-list');
      await tab.setInputFiles('#step-file', box);
      r.listBar = await bar();
      if (lang === 'en') await tab.screenshot({path: join(out, 'lt-bar.png')});
      await stop();
      r.list = await tab.evaluate(() => ({hidden: document.getElementById('cad-task')?.hidden ?? null, dialog: !!document.querySelector('#cad-step-dialog[open]'),
        status: document.getElementById('file-status').textContent}));
      await tab.unroute('**/api/model3d/cad/step-list');
      // at once: no bar
      await tab.setInputFiles('#step-file', box);
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {});
      r.fastHidden = await tab.evaluate(() => document.getElementById('cad-task')?.hidden ?? true);
      await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1500);
      const before = {tree: await tree(), undo: await tab.getAttribute('#undo-edit', 'title').catch(() => null)};
      // the mesh waits; Stop: the form says so and can mesh again
      await hold('/api/model3d/cad/mesh');
      await tab.click('#cad-mesh-generate').catch(() => {});
      r.meshBar = await bar();
      await stop();
      r.mesh = await tab.evaluate(() => ({status: document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? '', again: !document.getElementById('cad-mesh-generate')?.disabled}));
      await tab.unroute('**/api/model3d/cad/mesh');
      // a second import into the model: its replay waits; Stop: the same tree and Undo
      await hold('/api/model3d/cad/replay');
      await tab.setInputFiles('#step-file', box);
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 60000}).catch(() => {});
      await tab.click('#cad-step-import').catch(() => {});
      r.replayBar = await bar();
      await stop();
      await tab.unroute('**/api/model3d/cad/replay');
      r.after = {tree: await tree(), undo: await tab.getAttribute('#undo-edit', 'title').catch(() => null),
        said: await tab.evaluate(() => document.body.innerText.split('\n').filter(l => /Stopped waiting|기다리기를 멈췄/.test(l)))};
      r.before = before;
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    const stopped = (t, done, limit) => new RegExp(`^Stopped waiting for the CAD worker after \\d+ s\\. ${done} The CAD worker may still finish this work in the background, for at most ${limit} s from when it started; until then a new CAD request may be refused as busy\\.$`).test(t ?? '');
    check('LT long CAD requests: the solid list, a mesh and a replay shown with their seconds and limit; Stop leaves nothing imported and the model unchanged, in words; an answer at once shows no bar; in English and Korean',
      /^Reading box_mm\.step… \d+ s \(the CAD worker may take up to 60 s for this file\)\.$/.test(en.listBar ?? '')
      && /^box_mm\.step 읽는 중… \d+ s \(CAD 작업기는 이 파일에 60 s까지 걸릴 수 있습니다\)\.$/.test(ko.listBar ?? '')
      && en.list?.hidden === true && en.list.dialog === false && stopped(en.list.status, 'Nothing was imported\\.', 60)
      && /^CAD 작업기 기다리기를 멈췄습니다\(\d+ s 뒤\)\. 아무것도 가져오지 않았습니다\./.test(ko.list?.status ?? '')
      && en.fastHidden === true && ko.fastHidden === true
      && /^Preparing the faces and meshing… \d+ s \(the CAD worker may take up to 240 s for this model\)\.$/.test(en.meshBar ?? '')
      && stopped(en.mesh?.status, 'The model is unchanged\\.', 240) && en.mesh.again === true
      && /^면을 준비하고 메시를 만드는 중… /.test(ko.meshBar ?? '') && /^CAD 작업기 기다리기를 멈췄습니다/.test(ko.mesh?.status ?? '')
      && /^Rebuilding the model… \d+ s \(the CAD worker may take up to 60 s for this model\)\.$/.test(en.replayBar ?? '')
      && /^모델을 다시 만드는 중… /.test(ko.replayBar ?? '')
      && en.before?.tree?.length === 1 && JSON.stringify(en.after?.tree) === JSON.stringify(en.before.tree) && en.after.undo === en.before.undo
      && JSON.stringify(ko.after?.tree) === JSON.stringify(ko.before?.tree) && ko.after.undo === ko.before.undo
      // the replay names the edit it did not do, then the stop (the walk of batch 13)
      && en.after.said.some(t => t.startsWith('Not done: Import a solid from box_mm.step. ') && stopped(t.slice('Not done: Import a solid from box_mm.step. '.length), 'The model is unchanged\\.', 60)),
      result);
  }

  // ---- CP: the customer's path with an imported part: import, clean-up, air region, materials, conditions, mesh, run ----
  {
    let stepText = null;
    try {
      stepText = execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import sys', 'sys.path[:0] = [".", "../_support"]',
        'import test_studio_cad_defeature as D', 'from simcase.studio import cad_replay',
        'r = cad_replay.step_export(D.plate()[0])', 'sys.stdout.write(r["text"] if r.get("ok") else "")'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'});
    } catch (e) { stepText = null; }
    const result = {made: !!stepText};
    for (const lang of stepText ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      const tree = () => tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind] > span.cad-feature-title')].map(s => s.textContent));
      const set = async (sel, v) => { await tab.fill(sel, v).catch(() => {}); await tab.dispatchEvent(sel, 'change').catch(() => {}); };
      const previewed = async () => { await tab.click('#cad-prep-preview').catch(() => {}); await tab.waitForTimeout(300);
        await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(500);
        return tab.evaluate(() => ({state: document.getElementById('cad-preview-bar')?.dataset.state ?? null, measures: document.getElementById('cad-prep-measures')?.textContent ?? null,
          summary: document.getElementById('cad-prep-groups-summary')?.textContent ?? null, confirm: !!document.getElementById('cad-prep-confirm')})); };
      const apply = async () => { await tab.click('#cad-prep-confirm').catch(() => {}); await tab.click('#cad-preview-apply').catch(() => {});
        await tab.waitForFunction(() => !document.getElementById('cad-preview-bar') || document.getElementById('cad-preview-bar').hidden || !['shown', 'pending'].includes(document.getElementById('cad-preview-bar').dataset.state), null, {timeout: 120000}).catch(() => {});
        await tab.waitForTimeout(2500); };
      // File › Import CAD file…
      const file = join(out, 'cp-plate.step'); await writeFile(file, stepText);
      await tab.setInputFiles('#step-file', file);
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
      await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-prep-editor', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      r.imported = {tree: await tree(), message: await tab.evaluate(() => document.getElementById('file-status').textContent)};
      // Clean-up and regions: remove small features
      await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {});
      await set('#cad-defeature-holes', '4'); await set('#cad-defeature-fillets', '1.5'); await set('#cad-defeature-chamfers', '1.5');
      r.defeature = await previewed();
      await apply();
      r.cleaned = await tree();
      // an air region: a box enclosure 5 mm around the part
      await tab.selectOption('#cad-prep-kind', 'enclosure').catch(() => {});
      await tab.selectOption('#cad-enclosure-shape', 'box').catch(() => {}); await set('#cad-enclosure-margin', '5');
      r.enclosure = await previewed();
      await apply();
      r.enclosed = await tree();
      // Materials, then each body's material and the plate's heat source
      for (const [name, k] of [['Aluminium', 200], ['Air', 0.026]]) {
        await tab.fill('#cad-material-add input[type=text]', name).catch(() => {}); await tab.fill('#cad-material-add input[type=number]', String(k)).catch(() => {});
        await tab.click('#cad-material-add button').catch(() => {}); await tab.waitForTimeout(2500);
      }
      const materials = await tab.evaluate(() => [...document.querySelectorAll('#cad-materials li[data-material]')].map(l => [l.querySelector('input[type=text]')?.value ?? '', l.dataset.material]));
      const enclosureBody = (r.enclosed.at(-1) ?? '').match(/new (body\d+)/)?.[1] ?? 'body6';
      for (const [body, name, source] of [['body3', 'Aluminium', 1e6], [enclosureBody, 'Air', null]]) {
        for (const c of await tab.$$('#cad-bodies li input[type=checkbox]')) if (await c.isChecked()) await c.uncheck();
        await tab.check(`#cad-bodies li[data-body="${body}"] input[type=checkbox]`).catch(() => {});
        await tab.selectOption('#cad-body-settings select', materials.find(([n]) => n === name)?.[1] ?? '').catch(() => {});
        if (source !== null) await tab.fill('#cad-body-settings input[type=number] >> nth=0', String(source)).catch(() => {});
        await tab.click('#cad-body-settings button').catch(() => {}); await tab.waitForTimeout(2500);
      }
      r.bodies = await tab.evaluate(() => [...document.querySelectorAll('#cad-bodies li')].map(l => l.textContent.trim()));
      // 300 K on the enclosure's six outer faces
      const outer = ['x_low', 'x_high', 'y_low', 'y_high', 'z_low', 'z_high'].map(s => (r.enclosed.at(-1) ?? '').split(' · ')[0] ? `${enclosureBody}/${(r.enclosed.at(-1) ?? '').split(' · ')[0]}/${s}` : s);
      // the enclosure's outer faces in one click
      r.selectButton = await tab.evaluate(() => document.querySelector('.cad-select-enclosure')?.textContent ?? null);
      await tab.click('.cad-select-enclosure').catch(() => {}); await tab.waitForTimeout(500);
      r.picked = await tab.evaluate(() => [...document.querySelectorAll('#cad-face-list button[aria-pressed="true"]')].map(b => b.dataset.face));
      r.pickedAll = JSON.stringify([...r.picked].sort()) === JSON.stringify([...outer].sort());
      await tab.selectOption('#cad-condition-form select', 'fixed_temperature').catch(() => {});
      await tab.fill('#cad-condition-fields input[data-field=kelvin]', '300').catch(() => {});
      await tab.click('#cad-condition-form button >> nth=-1').catch(() => {}); await tab.waitForTimeout(2500);
      // the volume mesh at 3 mm, then Run steady heat
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '3').catch(() => {});
      await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForTimeout(500);
      await tab.waitForFunction(() => !document.getElementById('cad-mesh-generate')?.disabled, null, {timeout: 300000}).catch(() => {});
      await tab.waitForTimeout(800);
      r.mesh = await tab.evaluate(() => (document.querySelector('#cad-mesh-form')?.innerText.match(/(Nodes|절점)[^\n]*/) ?? [null])[0]);
      // stage 8: the steady heat's own estimate, before the run
      await tab.click('#cad-heat-estimate').catch(() => {});
      await tab.waitForFunction(() => (document.getElementById('cad-heat-estimate-text')?.textContent ?? '') !== '', null, {timeout: 60000}).catch(() => {});
      r.estimate = await tab.evaluate(() => document.getElementById('cad-heat-estimate-text')?.textContent ?? null);
      await tab.click('#cad-heat-run').catch(() => {});
      await tab.waitForSelector('article[data-cad-heat-result]', {timeout: 300000}).catch(() => {});
      await tab.waitForTimeout(1000);
      r.run = await tab.evaluate(() => ({result: document.querySelector('article[data-cad-heat-result]')?.innerText ?? null,
        message: document.getElementById('file-status').textContent,
        faces: [...document.querySelectorAll('#cad-results table')][0] ? [...[...document.querySelectorAll('#cad-results table')][0].rows].slice(1).map(tr => [tr.dataset.face, tr.cells[0].textContent, tr.cells[0].querySelector('[title]')?.title ?? null]) : [],
        error: document.getElementById('cad-heat')?.innerText.match(/Invalid heat result\.|열해석 결과를 확인할 수 없습니다\./)?.[0] ?? null}));
      // the temperature field: the plate alone at first (the air box starts hidden once a run, with a line saying so; the
      // walk of batch 13), its own colour scale; then all bodies (the air box's outside); then none
      await tab.evaluate(() => [...document.querySelectorAll('article[data-cad-heat-result] button')].find(b => /Show temperature field|온도장 보기/.test(b.textContent))?.click());
      await tab.waitForSelector('#cad-temperature-legend', {timeout: 30000}).catch(() => {});
      const field = () => tab.evaluate(() => ({legend: document.getElementById('cad-temperature-legend')?.textContent ?? null,
        bodies: [...document.querySelectorAll('#cad-temperature-bodies input')].map(i => [i.dataset.body, i.checked]), canvas: !!document.getElementById('cad-temperature-canvas')?.isConnected,
        airHidden: document.getElementById('cad-temperature-air-hidden')?.textContent ?? null}));
      r.fieldPlate = await field();
      await tab.screenshot({path: join(out, `cp-path-${lang}.png`)});
      await tab.click(`#cad-temperature-bodies input[data-body="${enclosureBody}"]`).catch(() => {}); await tab.waitForTimeout(1200);
      r.fieldAll = await field();
      await tab.click(`#cad-temperature-bodies input[data-body="${enclosureBody}"]`).catch(() => {}); await tab.waitForTimeout(1200);
      await tab.click('#cad-temperature-bodies input[data-body="body3"]').catch(() => {}); await tab.waitForTimeout(600);
      r.fieldNone = await field();
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    const range = t => { const m = (t ?? '').match(/(\d[\d.]*)–(\d[\d.]*) K/); return m ? [Number(m[1]), Number(m[2])] : null; };
    check('HE Estimate size beside Run steady heat, with no study: the steady heat run\'s tetrahedra, nodes, memory and time against the limits, in English and Korean',
      /^Up to about [\d,]+ tetrahedra, [\d,]+ nodes, [\d,]+ MB and [\d,]+ s \(limits 900,000 tetrahedra, [\d,]+ MB, [\d,]+ s\)\. These are upper figures, set so that a run is not refused late; a run usually needs less\. The tetrahedra, nodes and memory are 1\.86 times the count before meshing, about [\d,]+ tetrahedra \(the safety factor\); the time is for 1\.2 times it\.$/.test(en.estimate ?? '')
      && /^많아야 사면체 약 [\d,]+개, 절점 [\d,]+개, [\d,]+ MB, [\d,]+초\(한도 사면체 900,000개, [\d,]+ MB, [\d,]+초\)\. 실행이 늦게 거부되지 않도록 넉넉히 잡은 수치이며, 실제 실행은 대개 이보다 적게 듭니다\. 메시 전에 센 사면체 약 [\d,]+개에 안전 배수를 곱한 수치입니다: 사면체와 절점, 메모리에는 1\.86, 시간에는 1\.2\.$/.test(ko.estimate ?? ''),
      {en: en.estimate, ko: ko.estimate, mesh: en.mesh});
    check('CP the customer\'s path: an imported plate cleaned up, in an air region, with materials, 300 K outside, meshed and run, in English and Korean',
      result.made && /^Imported 1 solid from cp-plate\.step into the new model cp-plate: body3\./.test(en.imported?.message ?? '')
      && en.defeature?.state === 'shown' && en.defeature.summary === '5 groups found · 5 removed · 0 kept' && en.defeature.confirm === true
      && /^defeature\d+ · defeature body3 · holes ⌀ ≤ 4 mm/.test(en.cleaned?.at(-1) ?? '')
      && en.enclosure?.state === 'shown' && /Volume 40650 mm³/.test(en.enclosure.measures ?? '') && /^enclosure\d+ · new body\d+ · box around all bodies$/.test(en.enclosed?.at(-1) ?? '')
      && en.bodies?.length === 2 && /Aluminium \(mat\d+\) · 1000000 W\/m³/.test(en.bodies[0]) && /Air \(mat\d+\)/.test(en.bodies[1])
      && en.picked?.length === 6 && en.pickedAll === true && en.selectButton === 'Select the outer faces of enclosure5 (body6, 6)'
      && ko.selectButton === 'enclosure5(body6)의 바깥 면 6개 고르기' && ko.pickedAll === true && /^(Nodes|절점) \d+/.test(en.mesh ?? '')
      && en.run?.error === null && range(en.run.result)?.[0] === 300 && range(en.run.result)[1] > 300
      && /^h = 3 mm · 300–\d{3}\.\d{1,3} K$/m.test(en.run.result) && /^Steady heat run 1 finished: 300–\d{3}\.\d{1,3} K\. It is listed under Steady heat and in Results\.$/.test(en.run.message)
      && en.run.faces.length === 6 && en.run.faces.every(([f, text, title]) => title === f && text === `${f.split('/')[0]} · Enclosure · ${f.split('/')[2].replace('_', ' ')}`)
      && /^정상 열해석을 마쳤습니다: 결과 1\. 300–\d{3}\.\d{1,3} K\. 정상 열해석과 결과에 나옵니다\.$/.test(ko.run?.message ?? '') && ko.run.faces.every(([f, text]) => /· 외곽 영역 · /.test(text))
      && /^Blue 300 K — Red \d{3}\.\d{1,3} K · colour scale over the whole run$/.test(en.fieldAll?.legend ?? '') && en.fieldAll.canvas && JSON.stringify(en.fieldAll.bodies) === JSON.stringify([['body3', true], ['body6', true]])
      && /^Blue 6\d\d\.\d{1,3} K — Red 6\d\d\.\d{1,3} K · colour scale over the surface of the bodies shown \(body3\); the whole run: 300–6\d\d\.\d{1,3} K$/.test(en.fieldPlate?.legend ?? '') && en.fieldPlate.canvas
      && JSON.stringify(en.fieldPlate.bodies) === JSON.stringify([['body3', true], ['body6', false]]) && /^body6, the enclosure around the parts, is hidden so that the parts show; tick it above to see it\.$/.test(en.fieldPlate.airHidden ?? '')
      && en.fieldAll.airHidden === null
      && en.fieldNone?.legend === 'Choose at least one body to show.' && en.fieldNone.canvas === false
      && /색 범위: 보이는 바디\(body3\)의 표면/.test(ko.fieldPlate?.legend ?? '')
      && ko.defeature?.summary === '찾은 묶음 5개 · 지움 5개 · 남김 0개' && ko.picked?.length === 6
      && ko.run?.error === null && range(ko.run.result)?.[0] === 300 && Math.abs(range(ko.run.result)[1] - range(en.run.result)[1]) < 1e-6,
      result);
  }

  // ---- O2: a session with order 1 and order 2 structural runs saved, opened again, viewed and saved again ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    const doc = {...fixture.base, studies: [{id: 'study15', name: 'Plate', kind: 'structural', element_order: 2},
      {id: 'study16', name: 'Plate linear', kind: 'structural'}]};
    const watch = t => { t.on('console', m => { if (m.type() === 'error') errors.push(m.text()); }); t.on('pageerror', e => errors.push(String(e))); };
    const save = async t => {
      const done = t.waitForEvent('download', {timeout: 60000}).catch(() => null);
      await t.click('#file-menu-button'); await t.click('#menu-export'); await t.click('#menu-export-session');
      const asked = await t.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
      if (asked) await t.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
      const d = await done; return d ? readFile(await d.path(), 'utf8') : null;
    };
    const runs = t => t.evaluate(() => document.querySelectorAll('#cad-results details[data-run]').length);
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true}); watch(tab);
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'o2.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    // order 2, order 1, then order 2 again (two runs of one study to compare)
    for (const [id, n] of [['study15', 1], ['study16', 2], ['study15', 3]]) {
      await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(600);
      await tab.click('#cad-study-run-button').catch(() => {});
      for (let i = 0; i < 1200 && (await runs(tab)) < n; i++) await tab.waitForTimeout(250);
      await tab.waitForTimeout(800);
    }
    const o2 = {opened, ran: await runs(tab), message: await tab.evaluate(() => document.getElementById('file-status')?.textContent ?? '')};
    const first = await save(tab);
    await tab.close();
    o2.saved = !!first;
    const firstRuns = first ? JSON.parse(first).runs : [];
    o2.orders = firstRuns.map(r => r.mesh?.element_order ?? 1);
    o2.solver = firstRuns.map(r => Object.hasOwn(r, 'solver'));
    if (first) {
      const again = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true}); watch(again);
      await again.goto(base + '/workspace?fresh=1&lang=en'); await again.waitForTimeout(800);
      await again.setInputFiles('#session-file', {name: 'o2-saved.json', mimeType: 'application/json', buffer: Buffer.from(first)});
      await again.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
      await again.waitForTimeout(1500);
      o2.reopened = await again.evaluate(async () => {
        const ds = [...document.querySelectorAll('#cad-results details[data-run]')];
        for (const d of ds) d.open = true;
        await new Promise(r => setTimeout(r, 1500));
        const third = ds[2];
        // the second order 2 run against the first: a difference over the same mesh
        const pick = third?.querySelector('.cad-compare select');
        if (pick) { pick.value = pick.options[1]?.value ?? ''; pick.dispatchEvent(new Event('change')); await new Promise(r => setTimeout(r, 500)); }
        return {runs: ds.length, order: ds.map(d => d.querySelector('.cad-structure-order')?.textContent ?? null),
          maps: await (async () => { const out = []; for (const d of ds) { const sel = d.querySelector('select[id^="cad-structure-map-"]');
          if (sel) { sel.value = [...sel.options].find(o => o.value)?.value ?? ''; sel.dispatchEvent(new Event('change')); await new Promise(r => setTimeout(r, 1500)); }
          out.push(!!document.querySelector('#canvas canvas.cad-structure-map-canvas') && !d.querySelector('canvas')); } return out; })(),
          compareRows: third ? third.querySelectorAll('.cad-compare table tr').length - 1 : 0,
          compareRefusal: third?.querySelector('.cad-compare-refusal')?.textContent ?? null};
      });
      // the reproduction bundle of the first order 2 run
      // a map chosen draws the panel again, which opens only the newest run: open the first one again
      await again.evaluate(() => { const d = document.querySelector('#cad-results details[data-run]'); if (d) d.open = true; });
      const bundle = again.locator('#cad-results details[data-run] >> nth=0').locator('button.cad-export-go[data-export="bundle"]');
      const [zip] = await Promise.all([again.waitForEvent('download', {timeout: 120000}).catch(() => null), bundle.click().catch(() => {})]);
      o2.bundle = zip ? zip.suggestedFilename() : null;
      const second = await save(again);
      await again.close();
      o2.same = !!second && JSON.stringify(JSON.parse(second).runs) === JSON.stringify(firstRuns);
    }
    check('O2 order 1 and order 2 structural runs: the session is saved, opened again with its runs shown and compared, bundled, and saved again unchanged',
      o2.opened && o2.ran === 3 && o2.saved && JSON.stringify(o2.orders) === '[2,1,2]' && JSON.stringify(o2.solver) === '[true,false,true]'
      && o2.reopened?.runs === 3 && /^Solved at second order/.test(o2.reopened.order[0] ?? '') && o2.reopened.order[1] === null
      && o2.reopened.maps.every(Boolean) && o2.reopened.compareRows > 0 && o2.reopened.compareRefusal === null
      && /\.zip$/.test(o2.bundle ?? '') && o2.same, o2);
  }

  // ---- RV: browser recovery of a CAD model with order 2 and order 1 structural runs: kept, tab closed, restored ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    const doc = {...fixture.base, studies: [{id: 'study15', name: 'Plate', kind: 'structural', element_order: 2},
      {id: 'study16', name: 'Plate linear', kind: 'structural'}]};
    const KEPT = 'kept for recovery in this browser';
    const context = await browser.newContext({viewport: {width: 1440, height: 900}});
    const watch = t => { t.on('console', m => { if (m.type() === 'error') errors.push(m.text()); }); t.on('pageerror', e => errors.push(String(e))); };
    const runs = t => t.evaluate(() => document.querySelectorAll('#cad-results details[data-run]').length);
    const tab = await context.newPage(); watch(tab);
    // a tab that is not fresh keeps browser recovery
    await tab.goto(base + '/workspace'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'rv.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    const opened = await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false);
    for (const [id, n] of [['study15', 1], ['study16', 2]]) {
      await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(600);
      await tab.click('#cad-study-run-button').catch(() => {});
      for (let i = 0; i < 1200 && (await runs(tab)) < n; i++) await tab.waitForTimeout(250);
    }
    const kept = await tab.waitForFunction(k => (document.getElementById('autosave-status')?.textContent || '').endsWith(k), KEPT, {timeout: 60000}).then(() => true).catch(() => false);
    const rv = {opened, ran: await runs(tab), kept, footer: await tab.evaluate(() => document.getElementById('autosave-status')?.textContent ?? '')};
    await tab.close();
    // the tab closed, a new one restores the 3D model from the browser
    const again = await context.newPage(); watch(again);
    await again.goto(base + '/workspace'); await again.waitForTimeout(800);
    rv.offered = await again.waitForSelector('#resume-model3d', {timeout: 30000}).then(() => true).catch(() => false);
    await again.click('#resume-model3d').catch(() => {});
    await again.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
    await again.waitForTimeout(1500);
    rv.restored = await again.evaluate(async () => {
      const ds = [...document.querySelectorAll('#cad-results details[data-run]')];
      for (const d of ds) d.open = true;
      await new Promise(r => setTimeout(r, 1500));
      return {runs: ds.length, order: ds.map(d => d.querySelector('.cad-structure-order')?.textContent ?? null),
        maps: await (async () => { const out = []; for (const d of ds) { const sel = d.querySelector('select[id^="cad-structure-map-"]');
          if (sel) { sel.value = [...sel.options].find(o => o.value)?.value ?? ''; sel.dispatchEvent(new Event('change')); await new Promise(r => setTimeout(r, 1500)); }
          out.push(!!document.querySelector('#canvas canvas.cad-structure-map-canvas') && !d.querySelector('canvas')); } return out; })()};
    });
    await context.close();
    check('RV browser recovery keeps a CAD model with order 2 and order 1 structural runs, and a new tab restores both with their maps',
      rv.opened && rv.ran === 2 && rv.kept && rv.offered && rv.restored.runs === 2
      && /^Solved at second order/.test(rv.restored.order[0] ?? '') && rv.restored.order[1] === null && rv.restored.maps.every(Boolean), rv);
  }

  // ---- AR: an assembly's results (version 13 section 10): a steady heat run and a structural study of two placed instances
  // of one part, read with their qualified names, a body hidden in the field, saved, opened in a new tab, saved again and
  // restored from the browser ----
  {
    const n = k => `sketch1-${k}`, pts = {a: [0, 0], b: [20, 0], c: [20, 10], d: [0, 10]};
    const part = {id: 'partdef1', name: 'Bar', next_id: 10, files: [], workplanes: [], commands: [
      {op: 'sketch', id: 'sketch1', plane: 'XY', circles: [], arcs: [], points: Object.entries(pts).map(([p, xy]) => ({id: n(p), xy})),
        lines: ['ab', 'bc', 'cd', 'da'].map(e => ({id: n(e), start: n(e[0]), end: n(e[1])})),
        constraints: Object.entries(pts).flatMap(([p, xy]) => ['x', 'y'].map((axis, k) => ({id: n(p + axis), kind: 'coordinate', point: n(p), axis, value: xy[k]})))},
      {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}]};
    const side = (inst, e) => `${inst}:body3/extrude2/sketch1/side/sketch1-${e}`, end = (inst, e) => `${inst}:body3/extrude2/sketch1/${e}`;
    const props = {density: 2000, specific_heat: 500, poisson_ratio: 0.3, thermal_expansion: 1.2e-5};
    // two bars end to end along x, the part's default steel-like material and inst5's own softer one
    const doc = {format: 'openphysics-cad', version: 16, kind: 'assembly', name: 'Two bars', unit: 'mm', next_id: 100, parts: [part],
      instances: [{id: 'inst4', part: 'partdef1'}, {id: 'inst5', part: 'partdef1', placement: {translation: [20, 0, 0]}}],
      constraints: [{id: 'fix80', kind: 'fixed', instance: 'inst4'}, {id: 'fix81', kind: 'fixed', instance: 'inst5'}],
      materials: [{id: 'mat60', name: 'A', thermal_conductivity: 10, young_modulus: 2e11, ...props}, {id: 'mat61', name: 'B', thermal_conductivity: 40, young_modulus: 1e11, ...props}],
      bodies: [{body: 'partdef1:body3', material: 'mat60'}, {body: 'inst5:body3', material: 'mat61'}], interfaces: [],
      conditions: [{id: 'bc70', kind: 'fixed_temperature', kelvin: 400, faces: [side('inst4', 'da')], unresolved: []},
        {id: 'bc71', kind: 'fixed_temperature', kelvin: 300, faces: [side('inst5', 'bc')], unresolved: []},
        {id: 'bc72', kind: 'symmetry', faces: [side('inst4', 'da'), side('inst4', 'ab'), end('inst4', 'start'), side('inst5', 'ab'), end('inst5', 'start')], unresolved: []},
        {id: 'bc73', kind: 'force', fx: 1e4, fy: 0, fz: 0, faces: [side('inst5', 'bc')], unresolved: []}],
      studies: [{id: 'study90', name: 'Tension', kind: 'structural'}]};
    const KEPT = 'kept for recovery in this browser';
    const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const watch = t => { t.on('console', m => { if (m.type() === 'error') errors.push(m.text()); }); t.on('pageerror', e => errors.push(String(e))); };
    const save = async t => { const done = t.waitForEvent('download', {timeout: 60000}).catch(() => null);
      await t.click('#file-menu-button'); await t.click('#menu-export'); await t.click('#menu-export-session');
      const asked = await t.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
      if (asked) await t.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
      const d = await done; return d ? readFile(await d.path(), 'utf8') : null; };
    // what the results say: the steady field's bodies and legend, the study run's bodies table
    const shown = t => t.evaluate(async () => {
      const d = document.querySelector('#cad-results details[data-run]'); if (d) d.open = true;
      await new Promise(x => setTimeout(x, 800));
      return {field: [...document.querySelectorAll('#cad-temperature-bodies input[data-body]')].map(i => [i.dataset.body, i.checked]),
        legend: document.getElementById('cad-temperature-legend')?.textContent ?? null,
        study: d ? [...d.querySelectorAll('table')].find(x => /Bodies/.test(x.querySelector('caption')?.textContent ?? ''))
          ?.querySelectorAll('tr td:first-child') : null,
        studyBodies: d ? [...d.querySelectorAll('table')].filter(x => /^Bodies/.test(x.querySelector('caption')?.textContent ?? ''))
          .flatMap(x => [...x.querySelectorAll('tr td:first-child')].map(td => td.textContent)) : [],
        status: [...document.querySelectorAll('[role=status]')].map(e => e.textContent).filter(x => /Invalid/.test(x))}; });
    // the steady run's field, opened with its button when it is not shown
    const field = async t => {
      const b = await t.$('xpath=//button[normalize-space()="Show temperature field"]');
      if (b) { await b.click().catch(() => {}); await t.waitForSelector('#cad-temperature-legend', {timeout: 30000}).catch(() => {}); await t.waitForTimeout(800); }
      return shown(t); };
    const tab = await context.newPage(); watch(tab);
    await tab.goto(base + '/workspace'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'bars.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    const ar = {opened: await tab.waitForSelector('#cad-heat-run', {timeout: 90000}).then(() => true).catch(() => false)};
    await tab.click('#cad-heat-run').catch(() => {});
    await tab.waitForFunction(() => /Steady heat run 1 finished/.test(document.getElementById('file-status')?.textContent ?? ''), null, {timeout: 300000}).catch(() => {});
    ar.field = await field(tab);
    // a body left out of the field
    await tab.click('#cad-temperature-bodies input[data-body="inst5:body3"]').catch(() => {}); await tab.waitForTimeout(800);
    ar.hidden = await shown(tab);
    await tab.click('#cad-temperature-bodies input[data-body="inst5:body3"]').catch(() => {}); await tab.waitForTimeout(800);
    await tab.screenshot({path: join(out, 'assembly-field.png')});
    await tab.click('#cad-study-list button[data-study="study90"]').catch(() => {}); await tab.waitForTimeout(600);
    await tab.click('#cad-study-run-button').catch(() => {});
    await tab.waitForSelector('#cad-results details[data-run]', {timeout: 300000}).catch(() => {});
    await tab.waitForTimeout(1500);
    ar.screen = await shown(tab);
    ar.kept = await tab.waitForFunction(k => (document.getElementById('autosave-status')?.textContent || '').endsWith(k), KEPT, {timeout: 60000}).then(() => true).catch(() => false);
    await tab.screenshot({path: join(out, 'assembly-results.png')});
    const first = await save(tab);
    await tab.close();
    ar.saved = first ? JSON.parse(first).runs.map(r => [r.result, Object.keys(r)[3]]) : null;
    if (first) {
      const again = await context.newPage(); watch(again);
      await again.goto(base + '/workspace?fresh=1&lang=en'); await again.waitForTimeout(800);
      await again.setInputFiles('#session-file', {name: 'bars-saved.json', mimeType: 'application/json', buffer: Buffer.from(first)});
      await again.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
      await again.waitForTimeout(1500);
      ar.reopened = await field(again);
      const second = await save(again);
      await again.close();
      ar.same = !!second && JSON.stringify(JSON.parse(second).runs) === JSON.stringify(JSON.parse(first).runs);
    }
    const restore = await context.newPage(); watch(restore);
    await restore.goto(base + '/workspace'); await restore.waitForTimeout(800);
    ar.offered = await restore.waitForSelector('#resume-model3d', {timeout: 30000}).then(() => true).catch(() => false);
    await restore.click('#resume-model3d').catch(() => {});
    await restore.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
    await restore.waitForTimeout(1500);
    ar.restored = await field(restore);
    await context.close();
    for (const k of ['field', 'screen', 'hidden', 'reopened', 'restored']) if (ar[k]) delete ar[k].study;
    const both = '[["inst4:body3",true],["inst5:body3",true]]', bodies = '["inst4:body3","inst5:body3"]';
    check('AR an assembly\'s steady heat and structural results are read with their instance names, a body is hidden in the field, and they are saved, opened in a new tab, saved again unchanged and restored',
      ar.opened && JSON.stringify(ar.field.field) === both && /^Blue 300 K — Red 400 K/.test(ar.field.legend ?? '')
      && JSON.stringify(ar.screen.studyBodies) === bodies && !ar.screen.status.length
      && JSON.stringify(ar.hidden.field) === '[["inst4:body3",true],["inst5:body3",false]]' && /bodies shown \(inst4:body3\)/.test(ar.hidden.legend ?? '')
      && ar.kept && JSON.stringify(ar.saved) === '[["cad-steady-heat-v4","instances"],["cad-structural-v2","instances"]]'
      && JSON.stringify(ar.reopened?.studyBodies) === bodies && JSON.stringify(ar.reopened?.field) === both && ar.same
      && ar.offered && JSON.stringify(ar.restored.studyBodies) === bodies && JSON.stringify(ar.restored.field) === both, ar);
  }

  // ---- BT: two bonded tubes of two materials (the surface split at a bond, analysis_adapter 3): the joint's inner and outer
  // stress apart on screen, saved, opened, saved again and restored from the browser ----
  {
    // a quarter of tubes a-c (200 GPa) and c-b (70 GPa), plane strain by symmetry on all four flat sides, 100 MPa inside
    // the registered case JS1 (cad_warning_joint_cases.json): h is a twentieth of the quarter model's box
    // diagonal, D = sqrt(15² + 15² + 4²) = 21.587 mm; the curve tolerance lets the inner circle (r = 10) have 16 chords,
    // their sag s²/(8r) with a 5 % margin
    const A = 10, C = 12.5, B = 15, D = Math.hypot(B, B, 4), H = Number((D / 20).toPrecision(7));
    const TOL = Number((1.05 * (2 * Math.PI * A / 16) ** 2 / (8 * A)).toPrecision(6));
    const ring = (i, r0, r1) => { const s = `sketch${3 * i + 1}`, n = k => `${s}-${k}`;
      const points = {o: [0, 0], a: [r0, 0], b: [0, r0], c: [r1, 0], d: [0, r1]}, free = new Set(['by', 'dy']);
      return [{op: 'sketch', id: s, plane: 'XY', circles: [], points: Object.entries(points).map(([p, xy]) => ({id: n(p), xy})),
        lines: ['ac', 'bd'].map(e => ({id: n(e), start: n(e[0]), end: n(e[1])})), arcs: ['ab', 'cd'].map(e => ({id: n(e), center: n('o'), start: n(e[0]), end: n(e[1])})),
        constraints: Object.entries(points).flatMap(([p, xy]) => ['x', 'y'].map((axis, k) => [p, axis, xy[k]])).filter(([p, axis]) => !free.has(p + axis))
          .map(([p, axis, value]) => ({id: n(p + axis), kind: 'coordinate', point: n(p), axis, value}))},
        {op: 'extrude', id: `extrude${3 * i + 2}`, sketch: s, body: `body${3 * i + 3}`, operation: 'new', depth: 4, flip: false}]; };
    const face = (i, e) => `body${3 * i + 3}/extrude${3 * i + 2}/sketch${3 * i + 1}/${e === 'start' || e === 'end' ? e : `side/sketch${3 * i + 1}-${e}`}`;
    const both = e => [face(0, e), face(1, e)];
    const solid = {density: 1000, specific_heat: 1000, thermal_conductivity: 1, thermal_expansion: 0, poisson_ratio: 0.3};
    const doc = {format: 'openphysics-cad', version: 16, name: 'Bonded tubes', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...ring(0, A, C), ...ring(1, C, B)],
      materials: [{id: 'mat60', name: 'Steel', young_modulus: 200e9, ...solid}, {id: 'mat61', name: 'Aluminium', young_modulus: 70e9, ...solid}],
      bodies: [{body: 'body3', material: 'mat60'}, {body: 'body6', material: 'mat61'}], interfaces: [],
      conditions: [{id: 'bc70', kind: 'symmetry', faces: [...both('ac'), ...both('bd'), ...both('start'), ...both('end')], unresolved: []},
        {id: 'bc71', kind: 'pressure', pa: 100e6, faces: [face(0, 'ab')], unresolved: []}],
      studies: [{id: 'study99', name: 'Pressure', kind: 'structural'}]};
    const KEPT = 'kept for recovery in this browser';
    const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const watch = t => { t.on('console', m => { if (m.type() === 'error') errors.push(m.text()); }); t.on('pageerror', e => errors.push(String(e))); };
    const save = async t => { const done = t.waitForEvent('download', {timeout: 60000}).catch(() => null);
      await t.click('#file-menu-button'); await t.click('#menu-export'); await t.click('#menu-export-session');
      const asked = await t.waitForSelector('#save-name-dialog[open], #download-again[open]', {timeout: 3000}).then(h => h.evaluate(d => d.id), () => null);
      if (asked) await t.click(asked === 'save-name-dialog' ? '#save-name-download' : '#download-again-confirm');
      const d = await done; return d ? readFile(await d.path(), 'utf8') : null; };
    // the run's von Mises legend with each body shown alone: the joint is the inner tube's lowest and the outer's highest
    // stage 8 (item 9): the map is chosen in the run's box and drawn, with its legend and body choice, in the Graphics view
    const legends = t => t.evaluate(async () => {
      const d = document.querySelector('#cad-results details[data-run]'); if (!d) return null; d.open = true;
      const sel = d.querySelector('select[id^="cad-structure-map-"]');
      if (sel && sel.value !== 'von_mises') { sel.value = 'von_mises'; sel.dispatchEvent(new Event('change')); }
      await new Promise(x => setTimeout(x, 1500));
      const c = document.getElementById('canvas');
      const legend = () => c.querySelector('.cad-structure-legend')?.textContent ?? null, tick = id => c.querySelector(`.cad-map-bodies input[data-body="${id}"]`)?.click();
      const out = {all: legend()};
      tick('body6'); await new Promise(x => setTimeout(x, 1200)); out.inner = legend();
      tick('body6'); tick('body3'); await new Promise(x => setTimeout(x, 1200)); out.outer = legend();
      tick('body3'); await new Promise(x => setTimeout(x, 600));
      return out; });
    const mpa = (t, k) => { const m = /^Blue ([\d.]+) MPa — Red ([\d.]+) MPa/.exec(t ?? ''); return m ? Number(m[k]) : NaN; };
    // the rim's vertices per body (one vertex of each body at a place) and the mean von Mises of each side, from the record
    const joint = r => { const s = r.surface, f32 = b => new Float32Array(Uint8Array.from(Buffer.from(b, 'base64')).buffer), u32 = b => new Uint32Array(Uint8Array.from(Buffer.from(b, 'base64')).buffer);
      const pos = f32(s.positions), idx = u32(s.indices), tf = u32(s.triangle_faces), vm = f32(s.von_mises), names = s.regions.map(x => x.name), body = new Int32Array(pos.length / 3).fill(-1);
      for (let t = 0; t < tf.length; t++) { const b = names.indexOf(s.faces[tf[t]].minus[0]); for (let j = 0; j < 3; j++) body[idx[3 * t + j]] = b; }
      const key = v => [0, 1, 2].map(k => Math.round(pos[3 * v + k] * 1e7)).join(','), at = new Map(), sums = [[0, 0], [0, 0]];
      for (let v = 0; v < body.length; v++) if (body[v] === 0) at.set(key(v), v);
      let n = 0, above = 0;
      for (let v = 0; v < body.length; v++) if (body[v] === 1 && at.has(key(v))) { n++; const i = vm[at.get(key(v))], o = vm[v]; sums[0][0] += i; sums[1][0] += o; if (i > o) above++; }
      return {pairs: n, above, inner: sums[0][0] / n / 1e6, outer: sums[1][0] / n / 1e6}; };
    const tab = await context.newPage(); watch(tab);
    await tab.goto(base + '/workspace'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'tubes.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    const bt = {opened: await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false), h_mm: H, tolerance_mm: TOL};
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', String(H)).catch(() => {});
    await tab.fill('#cad-mesh-form [name=curve-tolerance-mm]', String(TOL)).catch(() => {});
    await tab.press('#cad-mesh-form [name=curve-tolerance-mm]', 'Tab').catch(() => {});
    await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(600);
    await tab.click('#cad-study-run-button').catch(() => {});
    await tab.waitForSelector('#cad-results details[data-run]', {timeout: 600000}).catch(() => {});
    await tab.waitForTimeout(1500);
    bt.screen = await legends(tab);
    bt.kept = await tab.waitForFunction(k => (document.getElementById('autosave-status')?.textContent || '').endsWith(k), KEPT, {timeout: 60000}).then(() => true).catch(() => false);
    await tab.screenshot({path: join(out, 'bonded-tubes.png')});
    const first = await save(tab);
    await tab.close();
    const record = first ? JSON.parse(first).runs[0] : null;
    bt.adapter = record?.versions?.analysis_adapter ?? null;
    bt.mesh = record ? {nodes: record.mesh.nodes, tetrahedra: record.mesh.tetrahedra, vertices: record.surface.counts.vertices} : null;
    bt.joint = record ? joint(record) : null;
    // the saved session opened in a fresh tab and saved again
    if (first) {
      const again = await context.newPage(); watch(again);
      await again.goto(base + '/workspace?fresh=1&lang=en'); await again.waitForTimeout(800);
      await again.setInputFiles('#session-file', {name: 'tubes-saved.json', mimeType: 'application/json', buffer: Buffer.from(first)});
      await again.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
      await again.waitForTimeout(1500);
      bt.reopened = await legends(again);
      const second = await save(again);
      await again.close();
      bt.same = !!second && JSON.stringify(JSON.parse(second).runs) === JSON.stringify(JSON.parse(first).runs);
    }
    // the first tab closed: a new tab restores the model and its run from the browser
    const restore = await context.newPage(); watch(restore);
    await restore.goto(base + '/workspace'); await restore.waitForTimeout(800);
    bt.offered = await restore.waitForSelector('#resume-model3d', {timeout: 30000}).then(() => true).catch(() => false);
    await restore.click('#resume-model3d').catch(() => {});
    await restore.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {});
    await restore.waitForTimeout(1500);
    bt.restored = await legends(restore);
    await context.close();
    // the acceptance run's ranges for JS1: the joint's mean von Mises per side, inner 222.346-358.164 MPa and outer 69.704-110.750
    // MPa, so that a mean of both sides (174 MPa before the split, E's measure) is on neither side; and at every
    // joint place the inner side's value above the outer's
    const inner = x => x >= 222.346 && x <= 358.164, outer = x => x >= 69.704 && x <= 110.75;
    check('BT two bonded tubes of 200 and 70 GPa: the joint\'s inner and outer stress apart on screen (adapter 3), saved, opened, saved again unchanged and restored from the browser',
      bt.opened && bt.adapter === 3 && bt.joint?.pairs >= 20 && bt.joint.above === bt.joint.pairs && inner(bt.joint.inner) && outer(bt.joint.outer)
      && inner(mpa(bt.screen?.inner, 1)) && outer(mpa(bt.screen?.outer, 2)) && bt.kept
      && JSON.stringify(bt.reopened) === JSON.stringify(bt.screen) && bt.same && bt.offered && JSON.stringify(bt.restored) === JSON.stringify(bt.screen), bt);
  }

  // ---- MH: bodies hidden in the model view, one choice with the results' Bodies shown (stage 8) ----
  {
    const bar = (i, y0, y1) => { const s = `sketch${3 * i + 1}`, n = k => `${s}-${k}`, pts = {a: [0, y0], b: [20, y0], c: [20, y1], d: [0, y1]};
      return [{op: 'sketch', id: s, plane: 'XY', circles: [], arcs: [], points: Object.entries(pts).map(([p, xy]) => ({id: n(p), xy})),
        lines: ['ab', 'bc', 'cd', 'da'].map(e => ({id: n(e), start: n(e[0]), end: n(e[1])})),
        constraints: Object.entries(pts).flatMap(([p, xy]) => ['x', 'y'].map((axis, k) => ({id: n(p + axis), kind: 'coordinate', point: n(p), axis, value: xy[k]})))},
        {op: 'extrude', id: `extrude${3 * i + 2}`, sketch: s, body: `body${3 * i + 3}`, operation: 'new', depth: 5, flip: false}]; };
    const side = (i, e) => `body${3 * i + 3}/extrude${3 * i + 2}/sketch${3 * i + 1}/side/sketch${3 * i + 1}-${e}`;
    const doc = {format: 'openphysics-cad', version: 16, name: 'Two bars', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...bar(0, 0, 10), ...bar(1, 10, 20)],
      materials: [{id: 'mat60', name: 'A', thermal_conductivity: 10}, {id: 'mat61', name: 'B', thermal_conductivity: 50}],
      bodies: [{body: 'body3', material: 'mat60'}, {body: 'body6', material: 'mat61'}], interfaces: [],
      conditions: [{id: 'bc70', kind: 'fixed_temperature', kelvin: 300, faces: [side(0, 'da')], unresolved: []},
        {id: 'bc71', kind: 'fixed_temperature', kelvin: 400, faces: [side(1, 'bc')], unresolved: []}], studies: []};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'bars.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-model-bodies', {timeout: 60000}).catch(() => {});
    await tab.waitForTimeout(800);
    const ticks = () => tab.evaluate(sel => [...document.querySelectorAll(`${sel} input[data-body]`)].map(i => [i.dataset.body, i.checked]), '#cad-model-bodies');
    const pixels = async () => (await tab.locator('#cad-canvas').screenshot()).toString('base64');
    const mh = {ticks: await ticks()};
    const p0 = await pixels();
    await tab.click('#cad-model-bodies input[data-body="body6"]'); await tab.waitForTimeout(800);
    mh.hidden = await ticks(); mh.redrawn = p0 !== await pixels();
    // a steady heat run: its field opens with the same body left out
    await tab.click('#cad-heat-run').catch(() => {});
    await tab.waitForSelector('#cad-temperature-legend', {timeout: 120000}).catch(() => {});
    await tab.waitForTimeout(800);
    mh.field = await tab.evaluate(() => ({ticks: [...document.querySelectorAll('#cad-temperature-bodies input[data-body]')].map(i => [i.dataset.body, i.checked]),
      legend: document.getElementById('cad-temperature-legend')?.textContent ?? null}));
    // back to the model: still hidden; then every body hidden says so
    await tab.click('#cad-result-model').catch(() => {}); await tab.waitForTimeout(800);
    mh.back = await ticks();
    await tab.click('#cad-model-bodies input[data-body="body3"]'); await tab.waitForTimeout(800);
    mh.none = await tab.evaluate(() => document.getElementById('cad-model-bodies-none')?.textContent ?? null);
    await tab.close();
    check('MH a body hidden in the model view is hidden in the results too, and stays hidden back in the model; every body hidden is said',
      JSON.stringify(mh.ticks) === '[["body3",true],["body6",true]]' && JSON.stringify(mh.hidden) === '[["body3",true],["body6",false]]' && mh.redrawn
      && JSON.stringify(mh.field.ticks) === '[["body3",true],["body6",false]]' && /colour scale over the surface of the bodies shown \(body3\)/.test(mh.field.legend ?? '')
      && JSON.stringify(mh.back) === '[["body3",true],["body6",false]]' && mh.none === 'Every body is hidden: choose one to show.', mh);
  }

  // ---- DS: version 16 section 5.2, "The sizes a body has": the plate's holes, fillets and chamfers found by a replay
  // that removes nothing; the sizes decide the groups that go, which are lit in the view; a group kept; the removal
  // previewed and applied; a body with nothing to remove, and an assembly, said in words ----
  {
    const made = {};
    try {
      execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import json, sys, copy', 'sys.path[:0] = [".", "../_support"]',
        'import test_studio_cad_defeature as D', 'out = {}',
        'out["plate"] = D.plate()[0]', 'out["bare"] = D.plate(holes=[], fillets=[], chamfers=[])[0]',
        'p = copy.deepcopy(out["plate"])',
        'out["assembly"] = {"format": "openphysics-cad", "version": 16, "kind": "assembly", "name": "Plates", "unit": "mm", "next_id": 900,' +
        ' "parts": [{"id": "partdef800", "name": "plate", "next_id": p["next_id"], "files": p["files"], "workplanes": p["workplanes"], "commands": p["commands"]}],' +
        ' "instances": [{"id": "inst801", "part": "partdef800"}], "constraints": [], "materials": [], "bodies": [], "interfaces": [], "conditions": [], "studies": []}',
        'json.dump(out, sys.stdout)'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8', env: {...process.env, PYTHONPATH: process.env.PYTHONPATH ?? ''}})
        .split('\n').filter(Boolean).slice(-1).forEach(line => Object.assign(made, JSON.parse(line)));
    } catch (e) { made.error = String(e).slice(0, 400); }
    const result = {made: Object.keys(made).filter(k => k !== 'error'), error: made.error ?? null};
    const asked = [];
    const open = async (tab, name, document, wait = '#cad-prep-editor', overEdit = false) => {
      await tab.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document}))});
      // a file opened over an edited model asks first, and opening without saving answers it; then this file's own model is waited for
      const ask = overEdit && await tab.waitForSelector('#leave-confirm[open]', {timeout: 15000}).then(() => true, () => false);
      if (ask) await tab.locator('#leave-confirm[open] #leave-go').click();
      if (overEdit) asked.push(ask);
      await tab.waitForFunction(file => (document.querySelector('#file-status')?.textContent ?? '').includes(file), `${name}.json`, {timeout: 30000}).catch(() => {});
      await tab.waitForSelector(wait, {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(1500);
    };
    // a size typed: the list and the light follow each keystroke ('input'), before the field is left
    const type = async (tab, sel, v) => { await tab.fill(sel, v).catch(() => {}); await tab.waitForTimeout(300); };
    const find = async tab => {
      await tab.click('#cad-defeature-find').catch(() => {});
      await tab.waitForSelector('#cad-defeature-survey-summary, #cad-defeature-survey-note.cad-refusal', {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(500);
    };
    const shown = tab => tab.evaluate(() => ({summary: document.getElementById('cad-defeature-survey-summary')?.textContent ?? null,
      note: document.getElementById('cad-defeature-survey-note')?.textContent ?? null,
      count: document.getElementById('cad-defeature-survey-count')?.textContent ?? null,
      rows: [...document.querySelectorAll('#cad-defeature-survey-groups li')].map(li => [li.dataset.kind, li.dataset.removed, li.dataset.kept])}));
    const pixels = async tab => (await tab.locator('#cad-canvas').screenshot()).toString('base64');
    for (const lang of made.plate ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      await open(tab, 'plate', made.plate);
      await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {});
      // nothing removed before a size is given for any kind
      await type(tab, '#cad-defeature-holes', ''); await type(tab, '#cad-defeature-fillets', ''); await type(tab, '#cad-defeature-chamfers', '');
      const p0 = await pixels(tab);
      await find(tab);
      r.found = await shown(tab);
      // holes up to 3 mm and fillets up to 1 mm go; the view lights them
      await type(tab, '#cad-defeature-holes', '3'); await type(tab, '#cad-defeature-fillets', '1');
      r.sized = await shown(tab);
      r.lit = p0 !== await pixels(tab);
      if (lang === 'en') await tab.screenshot({path: join(out, 'ds-survey.png')});
      // keep the first group that goes (a hole): it stays, the light follows
      await tab.click('#cad-defeature-survey-groups li[data-removed="true"] input[type=checkbox]').catch(() => {});
      await tab.waitForTimeout(400);
      r.kept = await shown(tab);
      // the removal of what is left, previewed and applied as one entry
      await tab.evaluate(() => { const b = document.getElementById('cad-preview-bar'); if (b) b.dataset.state = 'pending'; });
      await tab.click('#cad-prep-preview').catch(() => {});
      await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 180000}).catch(() => {});
      await tab.waitForTimeout(500);
      r.preview = await tab.evaluate(() => ({state: document.getElementById('cad-preview-bar')?.dataset.state ?? null,
        summary: document.getElementById('cad-prep-groups-summary')?.textContent ?? null,
        groups: [...document.querySelectorAll('#cad-prep-groups li')].map(li => li.dataset.kept)}));
      await tab.click('#cad-prep-confirm').catch(() => {});
      await tab.click('#cad-preview-apply').catch(() => {});
      await tab.waitForTimeout(400); await tab.waitForFunction(() => !document.querySelector('#cad-preview-bar[data-state=pending]'), null, {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(1500);
      r.applied = await tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind]')].map(li => li.dataset.kind).filter(k => k === 'defeature').length);
      // after the change of the model the survey is of an earlier model: it is dropped
      r.afterApply = await shown(tab);
      // a body with nothing to remove
      await open(tab, 'bare', made.bare, '#cad-prep-editor', true);
      await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {});
      await find(tab);
      r.bare = await shown(tab);
      // an assembly: where clean-up is done, in words
      await open(tab, 'assembly', made.assembly, '#cad-prep-assembly-note');
      r.assembly = await tab.evaluate(() => document.getElementById('cad-prep-assembly-note')?.textContent ?? null);
      await tab.close();
    }
    check('DS a file opened over the applied removal asks first, and opening without saving opens it, in English and Korean', asked.length === 2 && asked.every(Boolean), asked);
    const en = result.en ?? {}, ko = result.ko ?? {};
    // holes of 2 and 3 mm and the 1 mm fillet go at 3 mm and 1 mm
    const gone = rows => JSON.stringify(['hole', 'fillet', 'chamfer'].map(k => (rows ?? []).filter(r => r[0] === k && r[1] === 'true').length));
    check('DS the defeature survey lists the plate\'s holes, fillets and chamfers; the sizes decide what goes, lit in the view; a kept group stays; the removal applies; nothing found and an assembly are said',
      !result.error && en.found?.summary === 'body3: 4 holes ⌀ 2–6 mm · 2 fillets R 1–2 mm · 1 chamfer 1.414 mm wide.'
      && en.found.rows.length === 7 && en.found.rows.every(r => r[1] === 'false')
      && gone(en.sized?.rows) === '[2,1,0]' && /At these sizes 3 of 7 groups would be removed/.test(en.sized?.count ?? '') && en.lit
      && gone(en.kept?.rows) === '[1,1,0]' && en.kept.rows.filter(r => r[2] === 'true').length === 1
      && en.preview?.state === 'shown' && en.preview.summary === '3 groups found · 2 removed · 1 kept' && en.applied === 1 && en.afterApply?.summary === null
      && en.bare?.summary === 'No hole, fillet or chamfer was found on body3: there is nothing to remove.' && en.bare.rows.length === 0
      && /not in an assembly/.test(en.assembly ?? '')
      && ko.found?.summary === 'body3: 구멍 4개 ⌀ 2–6 mm · 필렛 2개 R 1–2 mm · 모따기 1개 1.414 mm 너비.' && /조립체가 아니라/.test(ko.assembly ?? '')
      && gone(ko.sized?.rows) === '[2,1,0]' && gone(ko.kept?.rows) === '[1,1,0]' && ko.preview?.summary === '찾은 묶음 3개 · 지움 2개 · 남김 1개' && ko.applied === 1, result);
  }

  // ---- MA: an assembly's bodies, named by instance (inst4:body3), hidden in the model view. Its results are not
  // checked here: Studio's record readers do not yet take an assembly's records (version 13 section 10) ----
  {
    const n = k => `sketch1-${k}`, pts = {a: [0, 0], b: [20, 0], c: [20, 10], d: [0, 10]};
    const part = {id: 'partdef1', name: 'Bar', next_id: 10, files: [], workplanes: [], commands: [
      {op: 'sketch', id: 'sketch1', plane: 'XY', circles: [], arcs: [], points: Object.entries(pts).map(([p, xy]) => ({id: n(p), xy})),
        lines: ['ab', 'bc', 'cd', 'da'].map(e => ({id: n(e), start: n(e[0]), end: n(e[1])})),
        constraints: Object.entries(pts).flatMap(([p, xy]) => ['x', 'y'].map((axis, k) => ({id: n(p + axis), kind: 'coordinate', point: n(p), axis, value: xy[k]})))},
      {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}]};
    const side = (inst, e) => `${inst}:body3/extrude2/sketch1/side/sketch1-${e}`;
    const doc = {format: 'openphysics-cad', version: 16, kind: 'assembly', name: 'Two bars', unit: 'mm', next_id: 100, parts: [part],
      instances: [{id: 'inst4', part: 'partdef1'}, {id: 'inst5', part: 'partdef1', placement: {translation: [0, 10, 0]}}],
      constraints: [{id: 'fix80', kind: 'fixed', instance: 'inst4'}, {id: 'fix81', kind: 'fixed', instance: 'inst5'}],
      materials: [{id: 'mat60', name: 'A', thermal_conductivity: 10}],
      bodies: [{body: 'partdef1:body3', material: 'mat60'}], interfaces: [],
      conditions: [{id: 'bc70', kind: 'fixed_temperature', kelvin: 300, faces: [side('inst4', 'ab')], unresolved: []},
        {id: 'bc71', kind: 'fixed_temperature', kelvin: 400, faces: [side('inst5', 'cd')], unresolved: []}], studies: []};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'assembly-bars.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-model-bodies', {timeout: 90000}).catch(() => {});
    await tab.waitForTimeout(800);
    const ticks = sel => tab.evaluate(sel => [...document.querySelectorAll(`${sel} input[data-body]`)].map(i => [i.dataset.body, i.checked]), sel);
    const pixels = async () => (await tab.locator('#cad-canvas').screenshot().catch(() => Buffer.from(''))).toString('base64');
    const ma = {ticks: await ticks('#cad-model-bodies')};
    const p0 = await pixels();
    await tab.click('#cad-model-bodies input[data-body="inst5:body3"]').catch(() => {}); await tab.waitForTimeout(800);
    ma.hidden = await ticks('#cad-model-bodies'); ma.redrawn = p0 !== await pixels();
    await tab.screenshot({path: join(out, 'ma-assembly-hidden.png')});
    // the other body hidden too: every body hidden is said; one shown again
    await tab.click('#cad-model-bodies input[data-body="inst4:body3"]').catch(() => {}); await tab.waitForTimeout(800);
    ma.none = await tab.evaluate(() => document.getElementById('cad-model-bodies-none')?.textContent ?? null);
    await tab.click('#cad-model-bodies input[data-body="inst5:body3"]').catch(() => {}); await tab.waitForTimeout(800);
    ma.back = await ticks('#cad-model-bodies');
    await tab.close();
    check('MA an assembly\'s bodies are listed by instance (inst4:body3, inst5:body3) and hidden one by one in the model view; every body hidden is said',
      JSON.stringify(ma.ticks) === '[["inst4:body3",true],["inst5:body3",true]]' && JSON.stringify(ma.hidden) === '[["inst4:body3",true],["inst5:body3",false]]' && ma.redrawn
      && ma.none === 'Every body is hidden: choose one to show.' && JSON.stringify(ma.back) === '[["inst4:body3",false],["inst5:body3",true]]', ma);
  }

  // ---- EO: second-order elements in structural studies ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    const docOf = c => ({...fixture.base, ...(c.materials ? {materials: c.materials} : {}), studies: c.studies});
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      const open = async doc => { await tab.setInputFiles('#session-file', {name: 'eo.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
        await tab.waitForSelector('#cad-study-list', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1500); };
      const pick = async id => { await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(800); };
      const panel = () => tab.evaluate(() => ({order: document.getElementById('cad-study-order')?.value ?? null, shown: document.getElementById('cad-study-element-order')?.hidden === false,
        notes: [...document.querySelectorAll('#cad-study-order-notes p')].map(p => ({key: p.dataset.note, text: p.textContent}))}));
      const runs = () => tab.evaluate(() => document.querySelectorAll('#cad-results details[data-run]').length);
      const runOnce = async count => {
        await tab.click('#cad-study-run-button').catch(() => {});
        for (let i = 0; i < 480 && (await runs()) < count; i++) {
          await tab.waitForTimeout(250);
          if (/second order|2차로 풀 수/.test(await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? ''))) break;
        }
        await tab.waitForTimeout(800);
        return tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details[data-run]')].at(-1); if (!d) return null; d.open = true;
          return {count: document.querySelectorAll('#cad-results details[data-run]').length, order: d.querySelector('.cad-structure-order')?.textContent ?? null,
            means: d.querySelector('.cad-structure-means')?.textContent ?? null}; });
      };
      // the structural study at 2: the ratio before a mesh, the count after it, a run at second order
      await open(docOf(fixture.run[0])); await pick('study15');
      r.before = await panel();
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '3').catch(() => {}); await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForTimeout(500); await tab.waitForFunction(() => !document.getElementById('cad-mesh-generate')?.disabled, null, {timeout: 300000}).catch(() => {});
      await pick('study15');
      r.after = await panel();
      r.second = await runOnce(1);
      // first order: Apply removes the key; the next run has no order line
      await pick('study15');
      await tab.selectOption('#cad-study-order', '1').catch(() => {});
      await tab.click('#cad-study-form button[type=submit]').catch(() => {}); await tab.waitForTimeout(2500);
      await pick('study15');
      r.first = {panel: await panel(), run: await runOnce(2)};
      if (lang === 'en') await tab.screenshot({path: join(out, 'eo-results.png')});
      await tab.close();
      // a table of Young's modulus, in a tab of its own: refused by its reason
      const t2 = await browser.newPage({viewport: {width: 1440, height: 900}});
      t2.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      t2.on('pageerror', e => errors.push(String(e)));
      await t2.goto(base + `/workspace?fresh=1&lang=${lang}`); await t2.waitForTimeout(800);
      await t2.setInputFiles('#session-file', {name: 'eo-table.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: docOf(fixture.run[3])}))});
      await t2.waitForSelector('#cad-study-list button[data-study="study15"]', {timeout: 60000}).catch(() => {}); await t2.waitForTimeout(1500);
      await t2.click('#cad-study-list button[data-study="study15"]').catch(() => {}); await t2.waitForTimeout(800);
      await t2.click('#cad-study-run-button').catch(() => {});
      await t2.waitForFunction(() => /second order|2차로 풀 수/.test(document.getElementById('cad-study-run-status')?.textContent ?? ''), null, {timeout: 120000}).catch(() => {});
      r.tables = await t2.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? null);
      await t2.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    const unknowns = t => Number((t?.match(/about ([\d,]+) unknowns|약 ([\d,]+)개입니다/) ?? []).slice(1).find(Boolean)?.replace(/,/g, '') ?? NaN);
    const edgeNodes = t => Number((t?.match(/([\d,]+) edge nodes|모서리 절점 ([\d,]+)개/) ?? []).slice(1).find(Boolean)?.replace(/,/g, '') ?? NaN);
    check('EO second-order elements: the order and its cost (exact for one body), a run at second order with its stress read at the nodes, back to first order, and a table refused by its reason, in English and Korean',
      en.before?.order === '2' && en.before.shown && en.before.notes[0]?.key === 'cost-mesh' && /about seven to eight times/.test(en.before.notes[0].text)
      && en.after?.notes[0]?.key === 'cost' && /instead of 366\./.test(en.after.notes[0].text)
      && /^Solved at second order: ten-node tetrahedra, [\d,]+ edge nodes added to the mesh's 122\.$/.test(en.second?.order ?? '')
      && unknowns(en.after.notes[0].text) === 3 * (122 + edgeNodes(en.second.order))
      && /^The colours are the stress read at the nodes/.test(en.second.means ?? '')
      && en.first?.panel?.order === '1' && JSON.stringify(en.first.panel.notes.map(n => n.key)) === '["bending"]' && en.first.run?.count === 2 && en.first.run.order === null && /^Stresses are each/.test(en.first.run.means ?? '')
      && /^Study study15 \(Plate\) cannot be solved at second order yet: body body3 has a material whose Young's modulus is a table against temperature/.test(en.tables ?? '')
      && /^2차로 풀었습니다: 10절점 사면체/.test(ko.second?.order ?? '') && unknowns(ko.after?.notes?.[0]?.text) === unknowns(en.after.notes[0].text)
      && ko.first?.run?.order === null && /^스터디 study15\(Plate\): 아직 2차로 풀 수 없습니다/.test(ko.tables ?? ''),
      result);
  }

  // ---- EF: the estimate of a second-order study beside first order, and Solve at first order (version 16 section 15.6) ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    const doc = {...fixture.base, ...(fixture.run[0].materials ? {materials: fixture.run[0].materials} : {}), studies: fixture.run[0].studies};
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      await tab.setInputFiles('#session-file', {name: 'ef.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study15"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1500);
      const pick = async () => { await tab.click('#cad-study-list button[data-study="study15"]').catch(() => {}); await tab.waitForTimeout(800); };
      const estimate = async h => {
        await tab.fill('#cad-mesh-form [name=mesh-size-mm]', String(h)).catch(() => {}); await tab.waitForTimeout(300);
        await pick();
        await tab.click('#cad-study-estimate').catch(() => {});
        await tab.waitForFunction(() => (document.getElementById('cad-study-estimate-text')?.textContent ?? '').length > 0, null, {timeout: 120000}).catch(() => {});
        await tab.waitForTimeout(300);
        return tab.evaluate(() => ({text: document.getElementById('cad-study-estimate-text')?.textContent ?? null,
          refused: document.getElementById('cad-study-estimate-text')?.dataset.refused ?? null,
          button: document.getElementById('cad-study-first-order')?.textContent ?? null,
          order: document.getElementById('cad-study-order')?.value ?? null}));
      };
      r.fits = await estimate(1);
      r.over = await estimate(0.28);
      if (lang === 'en') await tab.screenshot({path: join(out, 'ef-first-order.png')});
      await tab.click('#cad-study-first-order').catch(() => {}); await tab.waitForTimeout(2500);
      await pick();
      r.after = await tab.evaluate(() => ({order: document.getElementById('cad-study-order')?.value ?? null, button: !!document.getElementById('cad-study-first-order'),
        text: document.getElementById('cad-study-estimate-text')?.textContent ?? null}));
      r.again = await estimate(0.28);
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('EF the estimate of a second-order study gives first order beside it; refused for its unknowns at 0.28 mm, Solve at first order sets the study to first order, whose estimate fits, in English and Korean',
      /Second-order elements: about [\d,]+ unknowns/.test(en.fits?.text ?? '') && /At first order: about [\d,]+ MB and [\d,.]+ s\.$/.test(en.fits.text) && en.fits.button === null
      && en.over?.refused === 'true' && /unknowns/.test(en.over.text) && /At first order: about [\d,]+ MB and [\d,.]+ s\.$/.test(en.over.text) && en.over.button === 'Solve at first order'
      && en.after?.order === '1' && en.after.button === false
      && en.again?.refused === 'false' && !/At first order/.test(en.again.text) && /^Up to about [\d,]+ tetrahedra/.test(en.again.text)
      && /1차이면 약 [\d,]+ MB, [\d,.]+초입니다\.$/.test(ko.over?.text ?? '') && ko.over.button === '1차로 풀기' && ko.after?.order === '1',
      result);
  }

  // ---- CV: curved edges, the study option and a run (version 16 section 17) ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    // the element-order plate with a hole of 4 mm through it, its conditions on the plane ends as there
    const hole = {op: 'sketch', id: 'sketch90', plane: 'XY', points: [{id: 'hc', xy: [10.01, 5]}], lines: [], arcs: [],
      circles: [{id: 'hrim', center: 'hc', r: 1.9}], constraints: [{id: 'hcx', kind: 'coordinate', point: 'hc', axis: 'x', value: 10},
        {id: 'hcy', kind: 'coordinate', point: 'hc', axis: 'y', value: 5}, {id: 'hd', kind: 'diameter', curve: 'hrim', value: 4}]};
    const cut = {op: 'extrude', id: 'extrude91', sketch: 'sketch90', body: 'body3', operation: 'cut', depth: 5, flip: false};
    const doc = {...fixture.base, next_id: 100, commands: [...fixture.base.commands, hole, cut],
      ...(fixture.run[0].materials ? {materials: fixture.run[0].materials} : {}), studies: fixture.run[0].studies};
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const r = result[lang] = {};
      await tab.setInputFiles('#session-file', {name: 'cv.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study15"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1500);
      const pick = async () => { await tab.click('#cad-study-list button[data-study="study15"]').catch(() => {}); await tab.waitForTimeout(800); };
      const panel = () => tab.evaluate(() => { const box = document.getElementById('cad-study-shape'), label = document.getElementById('cad-study-shape-label');
        return {order: document.getElementById('cad-study-order')?.value ?? null, shown: !!label && !label.hidden, checked: box?.checked ?? null,
          label: label?.textContent?.trim() ?? null, notes: [...document.querySelectorAll('#cad-study-order-notes p')].map(p => ({key: p.dataset.note, text: p.textContent}))}; });
      const apply = async () => { await tab.click('#cad-study-form button[type=submit]').catch(() => {}); await tab.waitForTimeout(2500); await pick(); };
      await pick();
      r.straight = await panel();
      await tab.check('#cad-study-shape').catch(() => {}); await tab.waitForTimeout(300);
      r.ticked = await panel();
      await apply();
      r.applied = await panel();
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForTimeout(500); await tab.waitForFunction(() => !document.getElementById('cad-mesh-generate')?.disabled, null, {timeout: 300000}).catch(() => {});
      await pick();
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForFunction(() => document.querySelectorAll('#cad-results details[data-run]').length >= 1
        || /CAD_|cannot|없습니다/.test(document.getElementById('cad-study-run-status')?.textContent ?? ''), null, {timeout: 240000}).catch(() => {});
      await tab.waitForTimeout(800);
      r.run = await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results details[data-run]')].at(-1);
        if (!d) return {status: document.getElementById('cad-study-run-status')?.textContent ?? null}; d.open = true;
        return {shape: d.querySelector('.cad-structure-shape')?.textContent ?? null, straight: d.querySelectorAll('.cad-structure-straight li').length,
          nodal: /Largest von Mises read at the nodes|절점에서 읽은 최대 폰 미제스/.test(d.textContent)}; });
      if (lang === 'en') await tab.screenshot({path: join(out, 'cv-curved.png')});
      // first order clears the key: back at second order the box is not ticked
      await pick();
      await tab.selectOption('#cad-study-order', '1').catch(() => {}); await tab.waitForTimeout(300);
      r.first = await panel();
      await apply();
      await tab.selectOption('#cad-study-order', '2').catch(() => {}); await tab.waitForTimeout(300);
      r.again = await panel();
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    const keys = p => JSON.stringify((p?.notes ?? []).map(n => n.key));
    check('CV curved edges: the option beside second order, its note, kept by Apply, a run whose edges follow the hole with the nodal stress, cleared by first order, in English and Korean',
      en.straight?.order === '2' && en.straight.shown && en.straight.checked === false && en.straight.label === 'Curve the edges along round faces'
      && !keys(en.straight).includes('"shape"') && keys(en.ticked).includes('"shape"') && /cuts a circle into 12 pieces/.test(en.ticked.notes.find(n => n.key === 'shape')?.text ?? '')
      && en.applied?.checked === true && keys(en.applied).includes('"shape"')
      && /^Its edges follow the round faces \(curved ten-node tetrahedra\)/.test(en.run?.shape ?? '') && /The least Jacobian is [\d.]+ of the straight element's\.$/.test(en.run.shape) && en.run.nodal
      && en.first?.shown === false && en.again?.shown === true && en.again.checked === false
      && ko.straight?.label === '둥근 면을 따라 모서리 휘기' && /원이 12조각이 되게/.test(ko.ticked?.notes?.find(n => n.key === 'shape')?.text ?? '')
      && /^모서리가 둥근 면을 따릅니다\(휘어진 10절점 사면체\)/.test(ko.run?.shape ?? '') && ko.run.nodal && ko.again?.checked === false,
      result);
  }

  // ---- BO: File > Open of a bare CAD document (format openphysics-cad): the CAD screen, as a session's document ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad_v16_element_order.json', import.meta.url), 'utf8'));
    const part = {...fixture.base, studies: fixture.run[0].studies};
    const plate = fixture.base.commands;
    // two of the plate placed side by side: a version 16 assembly with one part definition
    const assembly = {format: 'openphysics-cad', version: 16, kind: 'assembly', name: 'Pair', unit: 'mm', next_id: 30,
      parts: [{id: 'partdef1', name: 'Plate', next_id: 20, files: [], workplanes: [], commands: plate}],
      instances: [{id: 'inst1', part: 'partdef1'}, {id: 'inst2', part: 'partdef1', placement: {translation: [30, 0, 0]}}],
      constraints: [{id: 'ac3', kind: 'fixed', instance: 'inst1'}, {id: 'ac4', kind: 'fixed', instance: 'inst2'}],
      materials: [], bodies: [], interfaces: [], conditions: [], studies: []};
    const newer = {...part, version: 99};
    const result = {};
    for (const [name, doc] of [['part', part], ['assembly', assembly], ['newer', newer]]) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(doc))});
      await tab.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked'
        || /open failed/.test(document.body.innerText), null, {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(1200);
      result[name] = await tab.evaluate(() => ({state: document.getElementById('mp-messages')?.dataset.m3State ?? null,
        studies: [...document.querySelectorAll('#cad-study-list button[data-study]')].map(b => b.dataset.study),
        instances: (document.body.innerText.match(/inst[12]:body3/g) ?? []).length,
        failed: (document.body.innerText.match(/[^\n]*open failed[^\n]*/) ?? [null])[0]}));
      await tab.close();
    }
    check('BO File > Open of a bare CAD document: a version 16 part and assembly reach the CAD screen as a session with no runs; a newer version is refused with the CAD reader\'s words',
      result.part?.state === 'checked' && JSON.stringify(result.part.studies) === '["study15"]' && result.part.failed === null
      && result.assembly?.state === 'checked' && result.assembly.instances > 0 && result.assembly.failed === null
      && result.newer?.state !== 'checked' && /open failed/.test(result.newer?.failed ?? '') && /newer Studio|version/i.test(result.newer.failed),
      result);
  }

  // ---- SAS: a STEP file with an assembly tree opened as an assembly, and a scaled placement refused beside the part import
  // (version 16 section 4.2.2) ----
  {
    const sas = {};
    const open = async (lang, file) => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#step-file', new URL(`../../tests/simcase/data/cad_step/stage10/${file}`, import.meta.url).pathname);
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(300);
      return tab;
    };
    const way = tab => tab.evaluate(() => ({radios: [...document.querySelectorAll('#cad-step-way input')].map(r => [r.value, r.checked, r.disabled]),
      text: document.getElementById('cad-step-way')?.textContent ?? null, refused: document.getElementById('cad-step-assembly-refused')?.textContent ?? null,
      go: document.getElementById('cad-step-import')?.textContent ?? null, goDisabled: document.getElementById('cad-step-import')?.disabled ?? null}));
    {
      const tab = await open('en', 'ia11_body_and_two_levels.step');
      sas.offer = await way(tab);
      await tab.click('#cad-step-way input[value=assembly]').catch(() => {});
      sas.chosen = await way(tab);
      await tab.screenshot({path: join(out, 'sas-assembly-choice.png')});
      await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-instances li', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      sas.opened = await tab.evaluate(() => ({instances: [...document.querySelectorAll('#cad-instances button[data-instance] .cad-instance-name')].map(s => s.textContent).filter((_, i) => i % 2 === 0),
        placements: [...document.querySelectorAll('#cad-instances .cad-instance-placement')].map(s => s.textContent)}));
      await tab.close();
    }
    {
      const tab = await open('ko', 'ia4_scale.step');
      sas.scaled = await way(tab);
      await tab.click('#cad-step-solids tr[data-solid] input[type=checkbox]:not([disabled])').catch(() => {});
      sas.scaledPart = await way(tab);
      await tab.close();
    }
    const o = sas.offer ?? {}, c = sas.chosen ?? {}, k = sas.scaled ?? {};
    check('SAS a file with an assembly tree offers "As an assembly" beside the default part import, with its counts; chosen, it opens 2 part definitions and 5 instances at the file\'s positions; a scaled placement is said beside the disabled choice in Korean and the part import stays usable',
      JSON.stringify(o.radios) === '[["part",true,false],["assembly",false,false]]' && /As an assembly \(2 part definitions and 5 instances, each fixed where the file places it; opens as a new model\)/.test(o.text ?? '')
      && c.go === 'Open as an assembly' && c.goDisabled === false
      && JSON.stringify(sas.opened?.instances) === '["frame_1 (inst4)","peg_in_frame (inst6)","frame_2 (inst8)","peg_in_frame (inst10)","peg_root (inst12)"]'
      && sas.opened.placements[2] === 'at (50, 0, 0) mm, turned 90° about (0, 0, 1)'
      && JSON.stringify(k.radios) === '[["part",true,false],["assembly",false,true]]' && /^이 파일은 조립체로 열 수 없습니다: 배치 \[0\.1\]이\(가\) 솔리드를 축척합니다/.test(k.refused ?? '')
      && sas.scaledPart?.goDisabled === false && sas.scaledPart.go === '가져오기',
      sas);
  }

  // ---- SAR: replacing the file of an assembly opened from it (version 16 section 4.3): IA1's file by IA18's replacing
  // file (the pin pair at (65, 0, 0), the block at (0, 0, 45)), pin_b freed of its fixed constraint first ----
  {
    const ia1 = await readFile(new URL('../../tests/simcase/data/cad_step/stage10/ia1_two_levels.step', import.meta.url), 'utf8');
    // the replacing file as studies/cad_assembly_step_fixtures.py ia1_replaced() writes it: two placements moved
    const replacing = ia1.replace("#19=CARTESIAN_POINT('',(60.0,0.0,0.0));", "#19=CARTESIAN_POINT('',(65.0,0.0,0.0));")
      .replace("#23=CARTESIAN_POINT('',(0.0,0.0,40.0));", "#23=CARTESIAN_POINT('',(0.0,0.0,45.0));");
    const sar = {made: replacing !== ia1 && (replacing.match(/65\.0,0\.0,0\.0|0\.0,0\.0,45\.0/g) ?? []).length === 2};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#step-file', {name: 'ia1_two_levels.step', mimeType: 'application/step', buffer: Buffer.from(ia1)});
      await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 120000}).catch(() => {});
      await tab.click('#cad-step-way input[value=assembly]').catch(() => {}); await tab.click('#cad-step-import').catch(() => {});
      await tab.waitForSelector('#cad-instances li', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      const rows = () => tab.evaluate(() => [...document.querySelectorAll('#cad-instances button[data-instance]')].map(b => [b.querySelector('.cad-instance-name')?.textContent, b.querySelector('.cad-instance-placement')?.textContent]));
      const pinB = (await rows()).find(r => /^pin_b /.test(r[0] ?? ''))?.[0]?.match(/\((inst\d+)\)/)?.[1];
      await tab.evaluate(id => { for (const li of document.querySelectorAll('#cad-constraints li[data-constraint]')) if (li.textContent.includes(`· ${id}`)) li.querySelector('button:last-of-type').click(); }, pinB);
      await tab.waitForTimeout(2500);
      await tab.setInputFiles('#cad-step-files input[data-replace-file]', {name: 'ia1_replaced.step', mimeType: 'application/step', buffer: Buffer.from(replacing)}).catch(() => {});
      await tab.waitForSelector('#cad-step-files .cad-step-files-assembly', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      sar[lang] = {pinB, rows: await rows(), lines: await tab.evaluate(() => [...document.querySelectorAll('#cad-step-files .cad-step-files-assembly')].map(p => [p.dataset.kind, p.textContent])),
        files: await tab.evaluate(() => [...document.querySelectorAll('#cad-step-files li')].map(li => li.textContent.replace(/\s+/g, ' ').trim()))};
      if (lang === 'en') await tab.screenshot({path: join(out, 'sar-replaced.png')});
      await tab.close();
    }
    const en = sar.en ?? {}, ko = sar.ko ?? {}, at = (r, name) => (r.rows ?? []).find(x => (x[0] ?? '').startsWith(name + ' '))?.[1];
    check('SAR replacing the assembly\'s file moves the instances the user left, keeps pin_b (freed of its fixed constraint) where it was and names it, in English and Korean',
      sar.made && at(en, 'pin_a') === 'at (65, 0, 0) mm, turned 90° about (1, 0, 0)' && at(en, 'block_1') === 'at (0, 0, 45) mm'
      && at(en, 'pin_b') === 'at (60, 0, 25) mm, turned 90° about (1, 0, 0)'
      && en.lines?.length === 1 && en.lines[0][0] === 'moved' && en.lines[0][1].includes(`pin_b (${en.pinB})`)
      && /ia1_replaced\.step/.test(en.files?.[0] ?? '')
      && ko.lines?.length === 1 && /^새 파일의 위치로 옮기지 않고 사용자가 놓은 자리에 두었습니다: pin_b/.test(ko.lines[0][1]),
      sar);
  }

  // ---- LC: a load on a face a left-out body covers, said under a real run's result (version 16 section 18.2) ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_covered_load.json', import.meta.url), 'utf8'));
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'lc.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {});
      await tab.click('#cad-study-bodies input[data-body="body8"]').catch(() => {});
      await tab.click('#cad-study-form button[type="submit"]').catch(() => {}); await tab.waitForTimeout(2000);
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForSelector('#cad-results .cad-structure-results', {timeout: 180000}).catch(() => {}); await tab.waitForTimeout(1000);
      result[lang] = await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-structure-covered')].map(p => [p.dataset.load, p.textContent]));
      if (lang === 'en') { await tab.evaluate(() => document.querySelector('#cad-results .cad-structure-covered')?.scrollIntoView()); await tab.screenshot({path: join(out, 'lc-covered-load.png')}); }
      await tab.close();
    }
    const [en] = result.en ?? [], [ko] = result.ko ?? [];
    check('LC a study leaving out the block that covers part of a pressure face says, under the run\'s result, that the pressure acts on the face except the part a listed body covers, the left-out block\'s part included; a load on a free face has no line, in English and Korean',
      result.en?.length === 1 && en[0] === 'bc72'
      && en[1] === 'Load bc72 acts on face body3 · Side · sketch1-bc except the part body6 covers (a contact between solved bodies, which takes no load), including the part body8 covers: a body the study leaves out neither holds nor pushes.'
      && result.ko?.length === 1 && /^하중 bc72은\(는\) 면 body3 · 옆면 · sketch1-bc에서 함께 푼 바디 body6이\(가\) 덮은 부분/.test(ko[1] ?? '') && /빼낸 바디 body8이\(가\) 덮은 부분도 포함합니다\./.test(ko[1] ?? ''),
      result);
  }

  // ---- LH: the note beside a thermo-structural study's heat mesh while it lists its bodies (version 16 section 18.3) ----
  {
    const fixture = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_covered_load.json', import.meta.url), 'utf8'));
    const doc = {...fixture, studies: [{id: 'study99', name: 'Study', kind: 'thermo_structural', reference_kelvin: 293.15}]};
    const result = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'lh.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(500);
      const notes = () => tab.evaluate(() => [...document.querySelectorAll('#cad-study-heat-mesh-notes p')].map(p => [p.dataset.note, p.className, p.textContent]));
      const r = result[lang] = {every: await notes()};
      await tab.click('#cad-study-bodies input[data-body="body8"]').catch(() => {}); await tab.waitForTimeout(300);
      r.listed = await notes();
      await tab.fill('#cad-mesh-heat-h', '4').catch(() => {}); await tab.waitForTimeout(300);
      r.several = await notes();
      if (lang === 'en') { await tab.evaluate(() => document.getElementById('cad-study-heat-mesh')?.scrollIntoView()); await tab.screenshot({path: join(out, 'lh-heat-mesh-note.png')}); }
      await tab.click('#cad-study-bodies input[data-body="body8"]').catch(() => {}); await tab.waitForTimeout(300);
      r.ticked = await notes();
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    check('LH with a body unticked, the heat mesh of a thermo-structural study says the heat is the whole model\'s; a different heat mesh warns that the run is refused; ticking every body takes the note away, in English and Korean',
      en.every?.length === 0 && en.listed?.length === 1 && en.listed[0][0] === 'heat_mesh_whole' && /^The heat is solved on the whole model, the bodies this study leaves out included/.test(en.listed[0][2])
      && en.several?.length === 1 && en.several[0][0] === 'heat_mesh_several' && en.several[0][1] === 'validation-warning' && /the run is refused\. Give the heat mesh the same values as the mesh, or tick every body under Bodies solved\.$/.test(en.several[0][2])
      && en.ticked?.length === 0
      && ko.listed?.[0]?.[0] === 'heat_mesh_whole' && /^열은 이 스터디가 빼는 바디까지 포함한 모델 전체에서/.test(ko.listed[0][2]) && /실행이 거부됩니다/.test(ko.several?.[0]?.[2] ?? '') && ko.ticked?.length === 0,
      result);
  }

  // ---- SK: a study form's entries not yet applied outlive Generate mesh, and an undo that changes the study drops
  // them with words ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const sk = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'sk.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {});
      const form = () => tab.evaluate(() => ({name: document.getElementById('cad-study-name')?.value,
        ticked: [...document.querySelectorAll('#cad-study-bodies input[data-body]')].map(x => [x.dataset.body, x.checked]),
        unapplied: !(document.getElementById('cad-study-unapplied')?.hidden ?? true), note: document.querySelector('#cad-studies > p:last-of-type')?.textContent ?? ''}));
      // an applied edit first (body6 left out), for the undo below to take back
      await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {});
      await tab.click('#cad-study-form button[type="submit"]').catch(() => {}); await tab.waitForTimeout(2000);
      sk[lang] = {applied: await form()};
      // entries not applied: a new name and body6 ticked again; then Generate mesh redraws the panel
      await tab.fill('#cad-study-name', 'Not yet').catch(() => {});
      await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {});
      sk[lang].entered = await form();
      await tab.click('#cad-mesh-generate').catch(() => {});
      await tab.waitForFunction(() => document.getElementById('cad-canvas')?.dataset.surface === 'mesh', null, {timeout: 120000}).catch(() => {});
      await tab.waitForTimeout(1000);
      sk[lang].meshed = await form();
      if (lang === 'en') { await tab.evaluate(() => document.getElementById('cad-study-form')?.scrollIntoView()); await tab.screenshot({path: join(out, 'sk-kept.png')}); }
      // an undo takes back the applied edit, so the study changed under the entries: they are dropped, with words
      await tab.click('#undo-edit').catch(() => {}); await tab.waitForTimeout(2500);
      sk[lang].undone = await form();
      await tab.close();
    }
    const en = sk.en ?? {}, ko = sk.ko ?? {};
    check('SK entries not yet applied (a name, a box ticked again) are still in the study form after Generate mesh, with a note that Apply has not used them; an undo that changes the study drops them and says so, in English and Korean',
      JSON.stringify(en.applied?.ticked) === '[["body3",true],["body6",false]]' && en.applied?.unapplied === false
      && en.entered?.name === 'Not yet' && en.entered?.unapplied === true
      && en.meshed?.name === 'Not yet' && JSON.stringify(en.meshed?.ticked) === '[["body3",true],["body6",true]]' && en.meshed?.unapplied === true
      && en.undone?.name !== 'Not yet' && en.undone?.unapplied === false
      && /^Entries not applied to .+ were dropped, because the study changed \(an undo or another edit\)\. Enter them again if they are still wanted\.$/.test(en.undone?.note ?? '')
      && ko.meshed?.name === 'Not yet' && ko.meshed?.unapplied === true && /적용하지 않은 입력을 버렸습니다/.test(ko.undone?.note ?? ''),
      sk);
  }

  // ---- ED: an applied kind change says nothing about dropped entries, also when the model goes back to one already
  // replayed (its replay answered at once, so the panel is drawn again before Apply returns); entries typed and then
  // taken away by an undo or a redo are still said to be dropped, in English and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const doc = {format: 'openphysics-cad', version: 16, name: 'Block', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'l1', start: 'a', end: 'b'}, {id: 'l2', start: 'b', end: 'c'}, {id: 'l3', start: 'c', end: 'd'}, {id: 'l4', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('o', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'l1'}), k('v1', 'vertical', {line: 'l2'}), k('h2', 'horizontal', {line: 'l3'}),
          k('v2', 'vertical', {line: 'l4'}), k('w', 'length', {line: 'l1', value: 20}), k('h', 'length', {line: 'l2', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'm', name: 'Steel', thermal_conductivity: 50, density: 7850, specific_heat: 470, young_modulus: 2e11, poisson_ratio: 0.3, thermal_expansion: 1.2e-5}],
      bodies: [{body: 'body3', material: 'm'}], interfaces: [], conditions: [], studies: [{id: 's1', name: 'S', kind: 'structural'}]};
    const ed = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'block.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-kind', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      const look = () => tab.evaluate(() => ({kind: document.getElementById('cad-study-kind')?.value ?? null, name: document.getElementById('cad-study-name')?.value ?? null,
        note: document.getElementById('cad-studies-note')?.textContent ?? ''}));
      const r = ed[lang] = {changes: []};
      // thermo_structural, back to structural (a model already replayed), transient_heat, back to structural
      for (const kind of ['thermo_structural', 'structural', 'transient_heat', 'structural']) {
        await tab.selectOption('#cad-study-kind', kind).catch(() => {});
        await tab.click('#cad-study-form button[type=submit]').catch(() => {}); await tab.waitForTimeout(1500);
        r.changes.push(await look());
      }
      // a name typed, not applied, then an undo (back to transient_heat): the entries are dropped, with words
      await tab.fill('#cad-study-name', 'Not yet').catch(() => {});
      await tab.click('#undo-edit').catch(() => {}); await tab.waitForTimeout(2000);
      r.undone = await look();
      // the same with a redo (structural again)
      await tab.fill('#cad-study-name', 'Not yet').catch(() => {});
      await tab.click('#redo-edit').catch(() => {}); await tab.waitForTimeout(2000);
      r.redone = await look();
      await tab.close();
    }
    const dropped = {en: /^Entries not applied to S were dropped, because the study changed \(an undo or another edit\)\./, ko: /S에 적용하지 않은 입력을 버렸습니다/};
    check('ED an applied kind change says nothing about dropped entries (structural, thermo_structural, back, transient_heat, back); a name typed and then taken away by an undo or a redo is said to be dropped; in English and Korean',
      ['en', 'ko'].every(lang => { const r = ed[lang] ?? {};
        return JSON.stringify((r.changes ?? []).map(c => c.kind)) === JSON.stringify(['thermo_structural', 'structural', 'transient_heat', 'structural'])
          && r.changes.every(c => c.note === '')
          && r.undone?.kind === 'transient_heat' && r.undone.name === 'S' && dropped[lang].test(r.undone.note)
          && r.redone?.kind === 'structural' && r.redone.name === 'S' && dropped[lang].test(r.redone.note); }),
      ed);
  }

  // ---- SN: a sweep's graph title and its points table's value column read the summary name's words, as the select
  // does, with the raw key as their tooltip; a name without words stays as it is; the CSV keeps the raw keys. The names
  // are those the server's record_summary gives the record fixtures of each study kind, with the second-order, flat
  // maximum and modes names; in English and Korean ----
  {
    const NAMES = {
      steady_heat: ["balance_w", "bodies/body3/maximum_k", "bodies/body3/minimum_k", "bodies/body5/maximum_k", "bodies/body5/minimum_k", "bodies/body7/maximum_k", "bodies/body7/minimum_k", "conditions_w/bc8", "conditions_w/bc91", "conditions_w/bc92", "interfaces_w/~body3|body5", "interfaces_w/~body3|body7", "maximum_k", "minimum_k"],
      transient_heat: ["balance_w", "bodies/body3/maximum_k", "bodies/body3/minimum_k", "conditions_w/bc95", "maximum_k", "minimum_k"],
      electric: ["bodies/body3/maximum_v", "bodies/body3/minimum_v", "bodies/body7/maximum_v", "bodies/body7/minimum_v", "conditions_a/bc91", "conditions_a/bc92", "interfaces_a/~body3|body7", "power_w", "resistance_ohm"],
      joule: ["balance_w", "bodies/body3/maximum_k", "bodies/body3/maximum_v", "bodies/body3/minimum_k", "bodies/body3/minimum_v", "bodies/body7/maximum_k", "bodies/body7/minimum_k", "conditions_a/bc91", "conditions_a/bc92", "conditions_w/bc93", "conditions_w/bc94", "conditions_w/bc96", "interfaces_w/~body3|body7", "maximum_k", "minimum_k", "power_w", "resistance_ohm"],
      structural: ["bodies/body3/max_displacement_mm", "bodies/body3/max_principal_pa", "bodies/body3/max_von_mises_pa", "bodies/body3/max_von_mises_without_flat_pa", "bodies/body3/min_principal_pa", "bodies/body6/max_displacement_mm", "bodies/body6/max_principal_pa", "bodies/body6/max_von_mises_pa", "bodies/body6/min_principal_pa", "bodies/body7/max_displacement_mm", "bodies/body7/max_principal_pa", "bodies/body7/max_von_mises_pa", "bodies/body7/min_principal_pa", "element_order", "load_work_j", "loads_n/bc71/x", "loads_n/bc71/y", "loads_n/bc71/z", "loads_n/bc73/x", "loads_n/bc73/y", "loads_n/bc73/z", "loads_n/bc84/x", "loads_n/bc84/y", "loads_n/bc84/z", "max_displacement_mm", "max_von_mises_pa", "max_von_mises_without_flat_pa", "overlaps_mm/~body3|body7", "reactions_n/bc70/magnitude", "reactions_n/bc70/x", "reactions_n/bc70/y", "reactions_n/bc70/z", "reactions_n/bc72/magnitude", "reactions_n/bc72/x", "reactions_n/bc72/y", "reactions_n/bc72/z", "reactions_n/bc81/magnitude", "reactions_n/bc81/x", "reactions_n/bc81/y", "reactions_n/bc81/z", "reactions_n/bc82/magnitude", "reactions_n/bc82/x", "reactions_n/bc82/y", "reactions_n/bc82/z", "reactions_n/bc83/magnitude", "reactions_n/bc83/x", "reactions_n/bc83/y", "reactions_n/bc83/z", "reactions_n/bc87/magnitude", "reactions_n/bc87/x", "reactions_n/bc87/y", "reactions_n/bc87/z", "reactions_n/bc88/magnitude", "reactions_n/bc88/x", "reactions_n/bc88/y", "reactions_n/bc88/z"],
      thermo_structural: ["balance_w", "bodies/body3/max_displacement_mm", "bodies/body3/max_principal_pa", "bodies/body3/max_von_mises_pa", "bodies/body3/maximum_k", "bodies/body3/maximum_v", "bodies/body3/min_principal_pa", "bodies/body3/minimum_k", "bodies/body3/minimum_v", "bodies/body7/max_displacement_mm", "bodies/body7/max_principal_pa", "bodies/body7/max_von_mises_pa", "bodies/body7/maximum_k", "bodies/body7/min_principal_pa", "bodies/body7/minimum_k", "conditions_a/bc91", "conditions_a/bc92", "conditions_w/bc70", "conditions_w/bc91", "conditions_w/bc92", "coupling/iterations", "interfaces_w/~body3|body7", "load_work_j", "max_displacement_mm", "max_von_mises_pa", "maximum_k", "minimum_k", "overlaps_mm/~body3|body7", "power_w", "reactions_n/bc81/magnitude", "reactions_n/bc81/x", "reactions_n/bc81/y", "reactions_n/bc81/z", "reactions_n/bc82/magnitude", "reactions_n/bc82/x", "reactions_n/bc82/y", "reactions_n/bc82/z", "reactions_n/bc83/magnitude", "reactions_n/bc83/x", "reactions_n/bc83/y", "reactions_n/bc83/z", "reactions_n/bc85/magnitude", "reactions_n/bc85/x", "reactions_n/bc85/y", "reactions_n/bc85/z", "reactions_n/bc92/magnitude", "reactions_n/bc92/x", "reactions_n/bc92/y", "reactions_n/bc92/z", "reactions_n/bc93/magnitude", "reactions_n/bc93/x", "reactions_n/bc93/y", "reactions_n/bc93/z", "reactions_n/bc94/magnitude", "reactions_n/bc94/x", "reactions_n/bc94/y", "reactions_n/bc94/z", "reactions_n/bc95/magnitude", "reactions_n/bc95/x", "reactions_n/bc95/y", "reactions_n/bc95/z", "resistance_ohm", "thermal_strain_max", "thermal_strain_min"],
      modes: ["element_order", "mass_kg", "mode_1_hz", "mode_2_hz", "mode_3_hz"]
    };
    const WORDS = {en: n => (/^mode_(\d+)_hz$/.exec(n) ? `Frequency of mode ${/^mode_(\d+)_hz$/.exec(n)[1]}` : {mass_kg: 'Mass of the solved bodies',
        max_von_mises_without_flat_pa: 'Largest von Mises without nearly flat elements', 'bodies/body3/max_von_mises_without_flat_pa': 'body3: largest von Mises without nearly flat elements'}[n]) ?? null,
      ko: n => (/^mode_(\d+)_hz$/.exec(n) ? `모드 ${/^mode_(\d+)_hz$/.exec(n)[1]}의 진동수` : {mass_kg: '푸는 바디의 질량',
        max_von_mises_without_flat_pa: '납작한 요소를 뺀 최대 폰 미제스', 'bodies/body3/max_von_mises_without_flat_pa': 'body3: 납작한 요소를 뺀 최대 폰 미제스'}[n]) ?? null};
    const k = (id, kind, f) => ({id, kind, ...f});
    const records = Object.entries(NAMES).map(([kind, names]) => {
      const doc = {format: 'openphysics-cad', version: 17, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
        commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}], lines: [{id: 'l1', start: 'a', end: 'b'}], arcs: [], circles: [],
          constraints: [k('w', 'length', {line: 'l1', value: 20})]}], materials: [], bodies: [], interfaces: [], conditions: [],
        studies: [...kind === 'steady_heat' ? [] : [{id: 'study8', name: 'Base', kind}]],
      };
      const parameter = {kind: 'dimension', sketch: 'sketch1', constraint: 'w'};
      doc.studies.push({id: 'study9', name: 'Sweep', kind: 'sweep', ...kind === 'steady_heat' ? {} : {study: 'study8'}, parameter, values: [10, 20]});
      const point = (value, d) => ({value, status: 'done', mesh_key: `m${value}`, mesh: {nodes: 5, tetrahedra: 6}, summary: names.map((n, i) => [n, i + d])});
      return {kind, record: {result: 'cad-sweep-v1', run: `sn-${kind}`, document: doc, study: 'study9', settings: {h_mm: 2}, versions: {},
        values: {parameter, points: [point(10, 1), point(20, 2)]}}};
    });
    const sn = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      sn[lang] = await tab.evaluate(async ({records, lang}) => {
        const V = await import('/workspace-assets/workspace-cad-sweep-results.mjs'), Y = await import('/workspace-assets/workspace-cad-summary.mjs');
        const word = (en, ko) => lang === 'ko' ? ko : en, out = {};
        for (const {kind, record} of records) {
          const host = document.createElement('div'); document.body.append(host);
          const box = V.mountSweepResults(host, record, {}, {word}), sel = box.querySelector('select');
          out[kind] = {csv: Y.cadSweepCsv(record).split(/\r?\n/)[0], names: []};
          for (const o of [...sel.options]) {
            sel.value = o.value; sel.dispatchEvent(new Event('change'));
            const graph = box.querySelector('.cad-sweep-graph'), th = box.querySelectorAll('.cad-sweep-table th')[2];
            out[kind].names.push({key: o.value, option: o.textContent, optionTip: o.title, graph: graph.querySelector('svg > text')?.textContent ?? '',
              graphTip: graph.getAttribute('title'), th: th?.textContent ?? '', thTip: th?.getAttribute('title') ?? null,
              line: graph.querySelector('polyline > title')?.textContent ?? ''});
          }
          host.remove();
        }
        return out;
      }, {records, lang});
      await tab.close();
    }
    const bad = [];
    for (const lang of ['en', 'ko']) for (const [kind, names] of Object.entries(NAMES)) {
      const got = sn[lang]?.[kind];
      if (!got || JSON.stringify(got.names.map(x => x.key)) !== JSON.stringify(names)) { bad.push([lang, kind, 'names']); continue; }
      // the CSV header keeps every raw key
      if (!names.every(n => got.csv.includes(n))) bad.push([lang, kind, 'csv']);
      for (const x of got.names) {
        const words = WORDS[lang](x.key), shown = words ?? x.key;
        // the graph's title is the name, then its unit in brackets when it has one (no empty "()" after a name without one)
        const ok = (x.graph === shown || (x.graph.startsWith(`${shown} (`) && !x.graph.endsWith('()'))) && x.th === shown && x.line === shown && x.option.startsWith(shown)
          && (words ? x.graphTip === x.key && x.thTip === x.key && x.optionTip === x.key : x.graphTip === null && x.thTip === null);
        if (!ok) bad.push([lang, kind, x]);
      }
    }
    check('SN a sweep\'s graph title and value column read each summary name\'s words as the select does, the raw key as their tooltip, names without words as they are, the CSV with its raw keys: every name of every study kind, in English and Korean',
      bad.length === 0, {bad: bad.slice(0, 6), counted: Object.fromEntries(Object.entries(NAMES).map(([k, v]) => [k, v.length]))});
  }

  // ---- TW: Compare with twice the size is offered once: with both the steady heat's estimate and a study's on screen,
  // only the study's, which answers for the study shown; with the steady heat's alone (no study, or a study run going,
  // whose estimate is not shown), the steady heat's as before; no id twice on the page; a fractional run size (2.5 mm, and
  // 0.75 mm whose double is fractional too) answered at both sizes and the larger one typed back; in English and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const block = studies => ({format: 'openphysics-cad', version: 16, name: 'Block', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [40, 0]}, {id: 'c', xy: [40, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'l1', start: 'a', end: 'b'}, {id: 'l2', start: 'b', end: 'c'}, {id: 'l3', start: 'c', end: 'd'}, {id: 'l4', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('o', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'l1'}), k('v1', 'vertical', {line: 'l2'}), k('h2', 'horizontal', {line: 'l3'}),
          k('v2', 'vertical', {line: 'l4'}), k('w', 'length', {line: 'l1', value: 40}), k('h', 'length', {line: 'l2', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 10, flip: false}],
      materials: [{id: 'm', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3}],
      bodies: [{body: 'body3', material: 'm'}], interfaces: [],
      conditions: [{id: 'bc5', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/l4'], unresolved: []},
        {id: 'bc6', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/l4'], unresolved: []},
        {id: 'bc7', kind: 'force', fx: 100, fy: 0, fz: 0, faces: ['body3/extrude2/sketch1/side/l2'], unresolved: []}],
      studies});
    const look = tab => tab.evaluate(() => {
      const ids = [...document.querySelectorAll('[id]')].map(e => e.id), seen = new Set(), twice = new Set();
      for (const id of ids) { if (seen.has(id)) twice.add(id); seen.add(id); }
      return {buttons: [...document.querySelectorAll('button')].filter(b => /^(Compare with twice the size|두 배 크기와 비교)$/.test(b.textContent)).map(b => b.id),
        heatRow: !!document.getElementById('cad-heat-estimate-row'), studyRun: !!document.getElementById('cad-study-run'),
        studyEstimate: !!document.getElementById('cad-study-estimate'), running: !!document.getElementById('cad-study-cancel'), duplicates: [...twice]};
    });
    // a fractional run size typed into the mesh field, Compare asked, its two lines and verdict read, then Use X mm
    const fraction = async (tab, prefix, h) => {
      await tab.evaluate(h => { const i = document.querySelector('#cad-mesh-form [name=mesh-size-mm]'); i.value = String(h);
        i.dispatchEvent(new Event('input', {bubbles: true})); i.dispatchEvent(new Event('change', {bubbles: true})); }, h);
      await tab.waitForTimeout(800);
      await tab.click(`#${prefix}-sizes`).catch(() => {}); await tab.waitForTimeout(300);
      // the answer to this click: the button enabled again and the box starting with this size, or holding a refusal
      // with no size lines (an earlier answer at another size can stay on screen until the page is drawn again)
      await tab.waitForFunction(([p, h]) => { const t = document.getElementById(`${p}-sizes-text`)?.textContent ?? '';
        return !document.getElementById(`${p}-sizes`)?.disabled && t !== '' && (t.startsWith(`${h} mm:`) || !/ mm: /.test(t)); }, [prefix, h], {timeout: 240000}).catch(() => {});
      const got = await tab.evaluate(p => ({lines: [...document.querySelectorAll(`#${p}-sizes-text p`)].map(x => [x.dataset.verdict ?? '', x.textContent]),
        use: document.getElementById(`${p}-sizes-use`)?.textContent ?? null}), prefix);
      await tab.click(`#${prefix}-sizes-use`).catch(() => {}); await tab.waitForTimeout(800);
      got.field = await tab.evaluate(() => document.querySelector('#cad-mesh-form [name=mesh-size-mm]')?.value ?? null);
      return got;
    };
    const tw = {};
    for (const lang of ['en', 'ko']) {
      const r = tw[lang] = {};
      for (const [name, doc] of [['both', block([{id: 's1', name: 'Pull', kind: 'structural'}])], ['heat', block([])]]) {
        const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
        tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
        tab.on('pageerror', e => errors.push(String(e)));
        await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
        await tab.setInputFiles('#session-file', {name: 'block.json', mimeType: 'application/json',
          buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
        await tab.waitForSelector('#cad-heat-estimate-row', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
        r[name] = await look(tab);
        if (name === 'both') {
          // the button left answers for the study shown: its sizes appear under the study's estimate
          await tab.click('#cad-study-sizes').catch(() => {});
          await tab.waitForFunction(() => (document.getElementById('cad-study-sizes-text')?.textContent ?? '') !== '', null, {timeout: 120000}).catch(() => {});
          r.answer = await tab.evaluate(() => ({study: document.getElementById('cad-study-sizes-text')?.textContent ?? '', heat: !!document.getElementById('cad-heat-sizes-text')}));
          if (lang === 'en') await tab.screenshot({path: join(out, 'tw-twice-once.png')});
          // a study run going: its estimate is not shown, so the steady heat's button is offered again
          await tab.click('#cad-study-run-button').catch(() => {});
          await tab.waitForSelector('#cad-study-cancel', {timeout: 10000}).catch(() => {});
          r.running = await look(tab);
          await tab.click('#cad-study-cancel').catch(() => {});
          for (let i = 0; i < 120 && await tab.$('#cad-study-cancel'); i++) await tab.waitForTimeout(250);
          await tab.waitForTimeout(800);
          r.after = await look(tab);
          // a fractional size, twice a whole one: 2.5 mm and 5 mm, asked by the study's button
          r.half = await fraction(tab, 'cad-study', 2.5);
        } else {
          // one whose double is fractional too: 0.75 mm and 1.5 mm, asked by the steady heat's button
          r.quarter = await fraction(tab, 'cad-heat', 0.75);
        }
        await tab.close();
      }
    }
    check('TW Compare with twice the size offered once: only the study\'s with both estimates on screen, answering for the study; the steady heat\'s alone without a study and while a study run goes; no id twice; fractional sizes (2.5 and 5 mm, 0.75 and 1.5 mm) estimated and the larger one used; in English and Korean',
      ['en', 'ko'].every(lang => { const r = tw[lang] ?? {};
        return r.both?.heatRow && r.both.studyEstimate && JSON.stringify(r.both.buttons) === '["cad-study-sizes"]' && r.both.duplicates.length === 0
          && r.heat?.heatRow && !r.heat.studyRun && JSON.stringify(r.heat.buttons) === '["cad-heat-sizes"]' && r.heat.duplicates.length === 0
          && r.answer?.study !== '' && r.answer?.heat === false
          && r.running?.running && !r.running.studyEstimate && JSON.stringify(r.running.buttons) === '["cad-heat-sizes"]' && r.running.duplicates.length === 0
          && JSON.stringify(r.after?.buttons) === '["cad-study-sizes"]' && r.after.duplicates.length === 0
          // fractional sizes are estimated, each line naming its size as typed and doubled, then the larger one used
          && [[r.half, 2.5, 5], [r.quarter, 0.75, 1.5]].every(([x, h, d]) => { const line = lang === 'en'
              ? s => new RegExp(`^${String(s).replace('.', '\\.')} mm: about [\\d,]+ tetrahedra and [\\d.,]+ s\\.$`)
              : s => new RegExp(`^${String(s).replace('.', '\\.')} mm: 사면체 약 [\\d,]+개, [\\d.,]+초\\.$`);
            return x?.lines?.length === 3 && line(h).test(x.lines[0][1]) && line(d).test(x.lines[1][1]) && x.lines[2][0] === 'fewer'
              && x.lines[2][1].includes(`${d} mm`) && x.use === (lang === 'en' ? `Use ${d} mm` : `${d} mm 쓰기`) && x.field === String(d); }); }),
      tw);
  }

  // ---- SW: a structural study's self-weight (version 16 section 19): a steel bar 10 × 10 × 100 mm hung from its top
  // face on rollers (ν = 0, so the hand values are exact): weight ρ·g·V = 0.7649187 N and the bottom's drop
  // ρ·g·L²/(2E) = 1.9123e-6 mm, which second-order elements hold exactly (a quadratic displacement); and two blocks
  // without densities where the study lists one: only the listed body is named, before the run and in its refusal ----
  {
    const bar = JSON.parse(await readFile(new URL('../../tests/simcase/cad10_hanging_bar.json', import.meta.url), 'utf8'));
    const blocks = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const light = {...blocks, materials: blocks.materials.map(({density, ...m}) => m),
      studies: blocks.studies.map(s => s.id === 'study99' ? {...s, bodies: ['body3']} : s)};
    const sw = {};
    const open = async (lang, doc) => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const records = [];
      tab.on('response', async r => { if (/\/api\/model3d\/cad\/runs\/[^/]+$/.test(r.url())) { try { const j = await r.json(); if (j?.record) records.push(j.record); } catch {} } });
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'sw.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {});
      return {tab, records};
    };
    for (const lang of ['en', 'ko']) {
      // the bar: gravity in one click, second order, Apply, Run
      {
        const {tab, records} = await open(lang, bar);
        await tab.click('#cad-study-gravity').catch(() => {});
        await tab.selectOption('#cad-study-order', '2').catch(() => {});
        await tab.click('#cad-study-form button[type="submit"]').catch(() => {}); await tab.waitForTimeout(2000);
        const written = await tab.evaluate(() => document.getElementById('cad-study-acceleration-on')?.checked);
        await tab.click('#cad-study-run-button').catch(() => {});
        await tab.waitForSelector('#cad-results .cad-structure-results', {timeout: 300000}).catch(() => {}); await tab.waitForTimeout(1000);
        const r = records.at(-1), v = r?.values?.structure ?? r?.values;
        sw[lang] = {written, weight: v?.weight_n ?? null, body: (b => Array.isArray(b) ? b.map(x => [x.body, x]) : Object.entries(b ?? {}))(v?.bodies ?? r?.bodies).map(([k, x]) => [k, x?.weight_n, x?.max_displacement_mm]),
          lines: await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-structure-weight')].map(p => [p.dataset.key ?? '', p.textContent])),
          status: await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? '')};
        if (lang === 'en') { await tab.evaluate(() => document.querySelector('#cad-results .cad-structure-weight')?.scrollIntoView()); await tab.screenshot({path: join(out, 'sw-hanging-bar.png')}); }
        await tab.close();
      }
      // two blocks without densities, the study listing body3: the note and the run's refusal name body3 alone
      {
        const {tab} = await open(lang, light);
        await tab.click('#cad-study-gravity').catch(() => {}); await tab.waitForTimeout(300);
        const note = await tab.evaluate(() => [...document.querySelectorAll('#cad-study-acceleration-notes p[data-note="density"]')].map(p => p.textContent));
        await tab.click('#cad-study-form button[type="submit"]').catch(() => {}); await tab.waitForTimeout(2000);
        await tab.click('#cad-study-run-button').catch(() => {});
        await tab.waitForFunction(() => /density|밀도/.test(document.getElementById('cad-study-run-status')?.textContent ?? ''), null, {timeout: 120000}).catch(() => {});
        sw[lang].light = {note, refusal: await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? '')};
        await tab.close();
      }
    }
    const W = 7800 * 9.80665 * 1e-5, DROP = 7800 * 9.80665 * 0.1 * 0.1 / (2 * 2e11) * 1e3;
    const near = (x, want, rel) => Number.isFinite(x) && Math.abs(x - want) <= rel * Math.abs(want);
    const en = sw.en ?? {}, ko = sw.ko ?? {}, [b] = en.body ?? [];
    check('SW the hanging steel bar under gravity: weight 0.7649187 N in the record (whole and for its one body) to 1e-9, the bottom drops ρgL²/(2E) = 1.9123e-6 mm to 1e-3 at second order, and the result says the weight, in English and Korean',
      en.written === true && Array.isArray(en.weight) && en.weight[0] === 0 && en.weight[1] === 0 && near(-en.weight[2], W, 1e-9)
      && en.body?.length === 1 && b[0] === 'body3' && near(-(b[1]?.[2]), W, 1e-9) && near(b[2], DROP, 1e-3)
      && /^Weight of the solved bodies under \(0, 0, −9\.807\) m\/s²: \(0, 0, −0\.76\d*\) N · 0\.76\d* N\./.test(en.lines?.[0]?.[1] ?? '')
      && /^푼 바디의 무게\(\(0, 0, −9\.807\) m\/s²\)/.test(ko.lines?.[0]?.[1] ?? ''),
      {en: {weight: en.weight, body: en.body, lines: en.lines, status: en.status}, ko: {lines: ko.lines}, W, DROP});
    check('SW two blocks without a density, the study listing body3: the note before the run (its Korean once, before its button) and the run\'s refusal name body3 and not body6, in English and Korean',
      en.light?.note?.length === 1 && /body3/.test(en.light.note[0]) && !/body6/.test(en.light.note[0])
      && /body3/.test(en.light?.refusal ?? '') && !/body6/.test(en.light?.refusal ?? '') && /density/.test(en.light?.refusal ?? '')
      && ko.light?.note?.length === 1 && (ko.light.note[0].match(/밀도가 없습니다/g) ?? []).length === 1 && / Material 0 열기$/.test(ko.light.note[0])
      && /body3/.test(ko.light?.refusal ?? '') && !/body6/.test(ko.light?.refusal ?? '') && /밀도/.test(ko.light?.refusal ?? ''),
      {en: en.light, ko: ko.light});
  }

  // ---- EA: the element-limit refusal's words (version 16 section 21): a bar at 0.3 mm is "at least" over the limit, and
  // the target size sets its count, so a larger size, without a number ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad10_hanging_bar.json', import.meta.url), 'utf8'));
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'ea.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-mesh-form [name=mesh-size-mm]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '0.3').catch(() => {});
    await tab.click('#cad-mesh-generate').catch(() => {});
    await tab.waitForFunction(() => /element limit/.test(document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? ''), null, {timeout: 120000}).catch(() => {});
    const ea = await tab.evaluate(() => ({status: document.querySelector('#cad-mesh-form p[role=status]')?.textContent ?? null,
      stats: !!document.getElementById('cad-mesh-stats')}));
    await tab.screenshot({path: join(out, 'ea-element-limit.png')});
    await tab.close();
    check('EA a bar at 0.3 mm is refused as at least over the element limit, with a larger size and no number',
      ea.status === 'The mesh would exceed the element limit (at least 1,866,034 tetrahedra counted, limit 900,000; the count stops once it passes the limit). Use a larger size, or larger body and face mesh sizes.'
      && ea.stats === false, ea);
  }
  // ---- CN: Count tetrahedra (version 16 section 21.2): the bar counted at three sizes without meshing; over the limit is
  // refused ("at least"), near it may still exceed the element limit at the margin, and well under it is expected to fit it ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad10_hanging_bar.json', import.meta.url), 'utf8'));
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    const asked = []; tab.on('request', q => { const u = q.url(); if (u.endsWith('/api/model3d/cad/count') || u.endsWith('/api/model3d/cad/mesh')) asked.push(u.split('/').pop()); });
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'cn.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-mesh-form [name=mesh-size-mm]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
    const countAt = async h => {
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', h).catch(() => {});
      await tab.click('#cad-mesh-count').catch(() => {});
      await tab.waitForFunction(() => { const l = document.getElementById('cad-mesh-count-result'); return l && l.dataset.verdict; }, null, {timeout: 120000}).catch(() => {});
      return tab.evaluate(() => { const l = document.getElementById('cad-mesh-count-result'); return {verdict: l?.dataset.verdict ?? null, text: l?.textContent ?? null}; });
    };
    const cn = {over: await countAt('0.3'), near: await countAt('0.4'), under: await countAt('0.6')};
    await tab.screenshot({path: join(out, 'cn-count.png')});
    await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '0.7').catch(() => {});
    cn.stale = await tab.evaluate(() => document.getElementById('cad-mesh-count-result')?.textContent ?? null);
    cn.asked = asked.slice(); cn.stats = await tab.evaluate(() => !!document.getElementById('cad-mesh-stats'));
    await tab.close();
    // version 16 section 24: a steady heat or electric run takes 900,000 tetrahedra, a count may reach 1,350,000 before
    // meshing, and a run with a structure 750,000, which the line gives its own size for
    check('CN Count tetrahedra on the bar without meshing: 0.3 mm refused (at least), 0.4 mm may still exceed the element limit at the 1.86 margin, 0.6 mm expected to fit it; a changed size takes the line away',
      cn.over.verdict === 'refused' && /^At 0\.3 mm, curve tolerance 0\.1 mm: counted at least 1,866,034 tetrahedra, over the 1,350,000 a count may reach before meshing \(the mesh itself may have 900,000\)\. The mesh would be refused\. Try \d+(\.\d+)? mm: counted about [\d,]+ tetrahedra there, within the limit even at the safety factor 1\.86\. A run with a structure takes at most 750,000 tetrahedra and would be refused at this size\. For one, try \d+(\.\d+)? mm: counted about [\d,]+ tetrahedra there, within 750,000 even at the safety factor 1\.86\.$/.test(cn.over.text ?? '')
      && cn.near.verdict === 'maybe' && /^At 0\.4 mm, curve tolerance 0\.1 mm: counted about [\d,]+ tetrahedra, limit 900,000\. The mesh may still exceed the element limit: with the safety factor 1\.86 the count is about [\d,]+, over the limit\. A larger mesh size lowers the count\. Generating the mesh tells for sure\. A run with a structure takes at most 750,000 tetrahedra and would be refused at this size\. For one, try \d+(\.\d+)? mm: counted about [\d,]+ tetrahedra there, within 750,000 even at the safety factor 1\.86\.$/.test(cn.near.text ?? '')
      && cn.under.verdict === 'fits' && /^At 0\.6 mm, curve tolerance 0\.1 mm: counted about [\d,]+ tetrahedra, limit 900,000\. Expected to fit the element limit: /.test(cn.under.text ?? '')
      && cn.stale === '' && JSON.stringify(cn.asked) === '["count","count","count"]' && cn.stats === false,
      cn);
  }
  // ---- GK: a study's gravity with its bodies washed out: the arrow drawn, and Gravity with an unticked body kept in the
  // form across Generate mesh, then applied (version 16 sections 18 and 19) ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'gk.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
    await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
    await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(800);
    // the canvas pixels of the arrow's colour (#b91c1c), read from a screenshot of the canvas; the view's triad has a few
    // red pixels of its own (its x axis), so the arrow is counted against the model drawn without it
    const red = async () => { const png = await (await tab.$('#cad-canvas'))?.screenshot().catch(() => null); if (!png) return -1;
      return tab.evaluate(async b64 => { const img = new Image(); img.src = 'data:image/png;base64,' + b64; await img.decode();
        const c = document.createElement('canvas'); c.width = img.width; c.height = img.height; const g = c.getContext('2d'); g.drawImage(img, 0, 0);
        const d = g.getImageData(0, 0, c.width, c.height).data; let n = 0;
        for (let i = 0; i < d.length; i += 4) if (d[i] > 150 && d[i + 1] < 60 && d[i + 2] < 60) n++; return n; }, png.toString('base64')); };
    const form = () => tab.evaluate(() => ({ticked: [...document.querySelectorAll('#cad-study-bodies input[data-body]')].map(x => x.checked),
      gravity: document.getElementById('cad-study-acceleration-on')?.checked ?? null, direction: document.getElementById('cad-study-acceleration-direction')?.value ?? null,
      unapplied: !(document.getElementById('cad-study-unapplied')?.hidden ?? true), surface: document.getElementById('cad-canvas')?.dataset.surface ?? null}));
    const gk = {before: await red()};
    await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {});
    await tab.click('#cad-study-gravity').catch(() => {}); await tab.waitForTimeout(600);
    gk.entered = {...await form(), red: await red()};
    await tab.click('#cad-mesh-generate').catch(() => {});
    await tab.waitForFunction(() => document.getElementById('cad-canvas')?.dataset.surface === 'mesh', null, {timeout: 120000}).catch(() => {});
    await tab.waitForTimeout(1200);
    gk.meshed = {...await form(), red: await red()};
    await tab.screenshot({path: join(out, 'gk-gravity-kept.png')});
    await tab.click('#cad-study-form button[type="submit"]').catch(() => {}); await tab.waitForTimeout(3000);
    gk.applied = await form();
    await tab.close();
    check('GK Gravity with a body unticked: the arrow is drawn over the model, and after Generate mesh the form still has the gravity (−Z) and the unticked box, not yet applied, with the arrow in the mesh view; Apply writes them',
      gk.before >= 0 && gk.before < 100 && gk.entered.gravity === true && gk.entered.red > gk.before + 500 && JSON.stringify(gk.entered.ticked) === '[true,false]'
      && gk.meshed.surface === 'mesh' && gk.meshed.gravity === true && gk.meshed.direction === '-z' && JSON.stringify(gk.meshed.ticked) === '[true,false]'
      && gk.meshed.unapplied === true && gk.meshed.red > gk.before + 500
      && gk.applied.gravity === true && JSON.stringify(gk.applied.ticked) === '[true,false]' && gk.applied.unapplied === false,
      gk);
  }

  // ---- LF: a face of a body the shown study leaves out, picked in the face list, says that body is not solved
  // (version 16 section 18); a face of a solved body says nothing, and ticking the body again takes the line away ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const lf = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'lf.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(800);
      const line = () => tab.evaluate(() => { const p = document.querySelector('#cad-boundaries .cad-face-left-out'); return p ? {text: p.textContent, bodies: p.dataset.bodies} : null; });
      const pick = async prefix => { await tab.click(`#cad-face-list button[data-face^="${prefix}/"]`).catch(() => {}); await tab.waitForTimeout(600); };
      await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {}); await tab.waitForTimeout(600);
      await pick('body6');
      const left = await line();
      await pick('body3');
      const solved = await line();
      await pick('body6');
      await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {}); await tab.waitForTimeout(600);
      const ticked = await line();
      if (lang === 'en') await tab.screenshot({path: join(out, 'lf-left-out-face.png')});
      lf[lang] = {left, solved, ticked};
      await tab.close();
    }
    check('LF a face of a body the study leaves out says it is not solved by that study, in English and Korean; a face of a solved body and the body ticked again say nothing',
      lf.en.left?.bodies === 'body6' && /^body6 is not solved by study .+, which leaves it out: its faces take no part in that study/.test(lf.en.left.text)
      && lf.ko.left?.bodies === 'body6' && /^body6은\(는\) 스터디 .+에서 빠져 풀지 않습니다\./.test(lf.ko.left.text)
      && lf.en.solved === null && lf.ko.solved === null && lf.en.ticked === null && lf.ko.ticked === null,
      lf);
  }

  // ---- CT: a curve tolerance the count route named (version 16 section 21.4): the count's line gives it with its count
  // and its cost, and Use N mm curve tolerance types it into the field, with no Undo step and nothing meshed. The reply
  // is the server's count of a small part given the keys NIST CTC-02 rc gets at 58.4 mm (the contract's table) ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const ct = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const meshed = [];
      tab.on('request', q => { if (/\/api\/model3d\/cad\/(mesh|runs)$/.test(q.url())) meshed.push(q.url()); });
      await tab.route('**/api/model3d/cad/count', async r => { const res = await r.fetch(); const j = await res.json();
        Object.assign(j, {estimate: 983717, tetrahedra: 983717, volume_tetrahedra: 40000, whole: true, limit: 900000, structure_limit: 600000,
          suggested_curve_tolerance_mm: 0.38, suggested_tolerance_estimate: 305016});
        delete j.suggested_h_mm; delete j.suggested_estimate; delete j.graded_share;
        await r.fulfill({response: res, json: j}); });
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'ct.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-mesh-count', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      const undoBefore = await tab.evaluate(() => document.getElementById('undo-edit')?.disabled ?? null);
      await tab.click('#cad-mesh-count').catch(() => {});
      await tab.waitForSelector('#cad-mesh-count-result[data-verdict]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(300);
      const before = await tab.evaluate(() => ({line: document.getElementById('cad-mesh-count-result')?.textContent ?? '',
        button: document.getElementById('cad-mesh-count-use-tolerance')?.textContent ?? null,
        field: document.querySelector('#cad-mesh-form [name=curve-tolerance-mm]')?.value ?? null}));
      if (lang === 'en') await tab.screenshot({path: join(out, 'ct-tolerance-named.png')});
      await tab.click('#cad-mesh-count-use-tolerance').catch(() => {}); await tab.waitForTimeout(500);
      const after = await tab.evaluate(() => ({line: document.getElementById('cad-mesh-count-result')?.textContent ?? '',
        button: document.getElementById('cad-mesh-count-use-tolerance')?.textContent ?? null,
        field: document.querySelector('#cad-mesh-form [name=curve-tolerance-mm]')?.value ?? null,
        undo: document.getElementById('undo-edit')?.disabled ?? null}));
      ct[lang] = {before, after, undoBefore, meshed: meshed.length};
      await tab.close();
    }
    check('CT a curve tolerance the count named: its count and cost in the line, Use 0.38 mm curve tolerance types it into the field, the count goes stale, no Undo step and nothing meshed, in English and Korean',
      /A larger curve tolerance helps here: 0\.38 mm counts about 305,016 tetrahedra, within 900,000 even at the safety factor 1\.86\. Curved faces are then divided into chords up to 0\.38 mm off them, so round edges get coarser/.test(ct.en.before.line)
      && ct.en.before.button === 'Use 0.38 mm curve tolerance' && ct.en.before.field === ''
      && /곡선 허용오차를 키우면 줄어듭니다: 0\.38 mm에서 사면체를 약 305,016개로 세며/.test(ct.ko.before.line) && /둥근 모서리가 거칠어집니다/.test(ct.ko.before.line)
      && ct.ko.before.button === '곡선 허용오차 0.38 mm 쓰기'
      && ['en', 'ko'].every(l => ct[l].after.field === '0.38' && ct[l].after.line === '' && ct[l].after.button === null
        && ct[l].after.undo === ct[l].undoBefore && ct[l].meshed === 0),
      ct);
  }

  // ---- SM: the mesher's refusal that says a smaller size may be worth trying (version 16 section 21.5): a time-out and
  // nearly flat tetrahedra, each with smaller_size and the refused size, worded in the mesh panel in English and Korean.
  // The replies stand in for the server's, which no part of the repository makes ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const sm = {};
    for (const lang of ['en', 'ko']) for (const kind of ['timeout', 'sliver']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const reply = kind === 'timeout'
        ? {ok: false, code: 'CAD_MESH_TIMEOUT', refused: 'CAD volume meshing timed out.', params: {smaller_size: true, h_mm: 1.66}}
        : {ok: false, code: 'CAD_MESH_QUALITY', refused: 'The volume mesh has nearly flat tetrahedra.', params: {reason: 'sliver', min_ratio: 2.4e-7, smaller_size: true, h_mm: 1.66}};
      await tab.route('**/api/model3d/cad/mesh', r => r.fulfill({status: 200, contentType: 'application/json', body: JSON.stringify(reply)}));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'sm.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-mesh-generate').catch(() => {}); await tab.waitForTimeout(1500);
      sm[`${lang}-${kind}`] = await tab.evaluate(() => document.querySelector('#cad-mesh-form [role=status]')?.textContent ?? null);
      await tab.close();
    }
    check('SM a mesher refusal with smaller_size adds that a size smaller than the refused one may be worth trying, naming none: a time-out and nearly flat tetrahedra, in English and Korean',
      sm['en-timeout'] === 'CAD volume meshing timed out. A mesh size smaller than 1.66 mm may also be worth trying.'
      && sm['ko-timeout'] === 'CAD 체적 메시 생성이 제한 시간을 넘었습니다. 1.66 mm보다 작은 메시 크기도 해 볼 만합니다.'
      && /nearly flat tetrahedra .*Try a different curve tolerance or mesh size; the model is unchanged\. A mesh size smaller than 1\.66 mm may also be worth trying\.$/.test(sm['en-sliver'] ?? '')
      && /거의 납작한 사면체가 있어.*모델은 바뀌지 않았습니다\. 1\.66 mm보다 작은 메시 크기도 해 볼 만합니다\.$/.test(sm['ko-sliver'] ?? ''),
      sm);
  }

  // ---- WM: the CAD worker ended past its memory limit (version 16 section 30): a file's listing and a mesh, each answered
  // CAD_WORKER memory, worded with the limit, the model unchanged and what to use instead, in English and Korean. The
  // replies stand in for the server's, which needs a model larger than the computer's memory ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad9_study_bodies_record.json', import.meta.url), 'utf8')).records.two_blocks.document;
    const refused = {ok: false, code: 'CAD_WORKER', refused: 'The CAD worker needed more than the 4,096 MB memory limit and was stopped. The model is unchanged. Use fewer instances or a simpler part.',
      params: {reason: 'memory', limit_mb: 4096, peak_mb: 4109.3}};
    const wm = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.route('**/api/model3d/cad/step-list', r => r.fulfill({status: 200, contentType: 'application/json', body: JSON.stringify(refused)}));
      await tab.route('**/api/model3d/cad/mesh', r => r.fulfill({status: 200, contentType: 'application/json', body: JSON.stringify(refused)}));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'wm.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-mesh-generate', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-mesh-generate').catch(() => {}); await tab.waitForTimeout(1500);
      const mesh = await tab.evaluate(() => document.querySelector('#cad-mesh-form [role=status]')?.textContent ?? null);
      await tab.setInputFiles('#step-file', new URL('../../tests/simcase/data/cad_step/box_mm.step', import.meta.url).pathname).catch(e => errors.push('step ' + e)); await tab.waitForTimeout(2000);
      const listing = await tab.evaluate(() => document.getElementById('file-status')?.textContent ?? null);
      wm[lang] = {mesh, listing};
      await tab.close();
    }
    check('WM the CAD worker ended past its memory limit: a mesh and a file\'s listing say the limit, the model unchanged and what to use instead, with the server\'s setting and no "try again", in English and Korean',
      /^The CAD worker needed more than the 4,096 MB memory limit and was stopped\. The model is unchanged\. Use fewer instances or a simpler part\. By default the limit is half of the computer's memory; the Studio server's setting OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB raises it\.$/.test(wm.en.mesh ?? '')
      && /The CAD worker needed more than the 4,096 MB memory limit to read this file and was stopped\. The model is unchanged\. Use a file with fewer or simpler solids\./.test(wm.en.listing ?? '')
      && /^CAD 작업기에 메모리 한도 4,096 MB보다 많은 메모리가 필요해 멈췄습니다\. 모델은 그대로입니다\. 인스턴스 수를 줄이거나 더 단순한 부품을 쓰세요\./.test(wm.ko.mesh ?? '')
      && /이 파일을 읽는 데 CAD 작업기에 메모리 한도 4,096 MB보다 많은 메모리가 필요해 멈췄습니다\. 모델은 그대로입니다\. 솔리드가 더 적거나 단순한 파일을 쓰세요\./.test(wm.ko.listing ?? '')
      && !/again|다시/.test(JSON.stringify(wm)),
      wm);
  }

  // ---- SC: a first-order run too stiff on its mesh (version 16 section 20): the thin plate bent at 2 mm says that it bends
  // too little and about how far it really bends, beside the displacement, and Solve at second order sets the study ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad11_stiff_plate.json', import.meta.url), 'utf8'));
    const sc = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const records = [];
      tab.on('response', async r => { if (/\/api\/model3d\/cad\/runs\/[^/]+$/.test(r.url())) { try { const j = await r.json(); if (j?.record) records.push(j.record); } catch {} } });
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'sc.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {});
      await tab.waitForTimeout(800);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForSelector('#cad-results .cad-structure-results', {timeout: 180000}).catch(() => {}); await tab.waitForTimeout(1000);
      const r = records.at(-1);
      sc[lang] = {stiff: r?.stiff_cells ?? null,
        note: await tab.evaluate(() => { const d = document.querySelector('#cad-results .cad-structure-stiff'); return d ? {of: d.dataset.of, text: d.querySelector('p')?.textContent ?? '', button: d.querySelector('button')?.textContent ?? null} : null; }),
        cell: await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-structure-results table')].find(t => /Bodies|바디/.test(t.querySelector('caption')?.textContent ?? ''))?.querySelectorAll('tr')[1]?.children[1]?.textContent ?? null)};
      if (lang === 'en') { await tab.evaluate(() => document.querySelector('#cad-results .cad-structure-stiff')?.scrollIntoView()); await tab.screenshot({path: join(out, 'sc-stiff.png')}); }
      await tab.click('#cad-results .cad-structure-second-order').catch(() => {}); await tab.waitForTimeout(2500);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(800);
      sc[lang].order = await tab.evaluate(() => document.getElementById('cad-study-order')?.value ?? null);
      sc[lang].after = await tab.evaluate(() => !!document.querySelector('#cad-results .cad-structure-second-order'));
      await tab.close();
    }
    const en = sc.en ?? {}, ko = sc.ko ?? {}, f = en.stiff?.ratio > 0 ? Number((1 / en.stiff.ratio).toPrecision(2)) : null;
    check('SC the thin plate bent at first order on a 2 mm mesh: its record says it is too stiff (deflection); the result says beside the displacement that it bends too little, about 1 / ratio times as far, with the advice, and Solve at second order sets the study to second order, in English and Korean',
      en.stiff?.of === 'deflection' && JSON.stringify(en.stiff.bodies) === '["body3"]' && en.stiff.ratio < 0.85
      && en.note?.of === 'deflection' && en.note.text === `First-order elements are too stiff on this mesh, so this result bends too little: body3 really bends about ${f} times as far (an estimate, from the jumps of the stress between elements). Its bending stresses are usually too low as well. Solve the study with second-order elements, or with a finer mesh.`
      && en.note.button === 'Solve at second order' && / \(bends too little\)$/.test(en.cell ?? '')
      && en.order === '2' && en.after === false
      && /^이 메시에서는 1차 요소가 너무 뻣뻣해 이 결과는 덜 휩니다\. body3은\(는\) 실제로 약 [\d.]+배만큼 휩니다/.test(ko.note?.text ?? '') && ko.note?.button === '2차로 풀기'
      && / \(덜 휨\)$/.test(ko.cell ?? '') && ko.order === '2',
      sc);
  }

  // ---- SE: a heated first-order structure too stiff on its mesh (version 16 section 20, of "energy"): the plate fixed at
  // one end and held at 300 K and 400 K on two side faces says its stresses and displacements may be off, never that it
  // bends too little ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad11_stiff_heated.json', import.meta.url), 'utf8'));
    const se = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const records = [];
      tab.on('response', async r => { if (/\/api\/model3d\/cad\/runs\/[^/]+$/.test(r.url())) { try { const j = await r.json(); if (j?.record) records.push(j.record); } catch {} } });
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'se.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-list button[data-study="study99"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(1000);
      await tab.fill('#cad-mesh-form [name=mesh-size-mm]', '2').catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {});
      await tab.waitForTimeout(800);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForSelector('#cad-results .cad-structure-results', {timeout: 180000}).catch(() => {}); await tab.waitForTimeout(1000);
      se[lang] = {stiff: records.at(-1)?.stiff_cells ?? null,
        note: await tab.evaluate(() => { const d = document.querySelector('#cad-results .cad-structure-stiff'); return d ? {of: d.dataset.of, text: d.querySelector('p')?.textContent ?? '', button: d.querySelector('button')?.textContent ?? null} : null; }),
        cell: await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-structure-results table')].find(t => /Bodies|바디/.test(t.querySelector('caption')?.textContent ?? ''))?.querySelectorAll('tr')[1]?.children[1]?.textContent ?? null)};
      await tab.close();
    }
    const en = se.en ?? {}, ko = se.ko ?? {};
    check('SE the heated plate at first order on a 2 mm mesh: its record says it is too stiff of "energy"; the result says that its stresses and displacements may be off, with the advice and Solve at second order, and nothing of a deflection, in English and Korean',
      en.stiff?.of === 'energy' && JSON.stringify(en.stiff.bodies) === '["body3"]'
      && en.note?.of === 'energy' && en.note.text === 'First-order elements are too stiff on this mesh in body3, so the stresses and displacements of this result may be off (an estimate, from the jumps of the stress between elements). Solve the study with second-order elements, or with a finer mesh.'
      && en.note.button === 'Solve at second order' && !/bends too little/.test(en.cell ?? 'x') && /^[\d.]+ (mm|µm)$/.test(en.cell ?? '')
      && /^이 메시에서는 body3의 1차 요소가 너무 뻣뻣해, 이 결과의 응력과 변위가 틀릴 수 있습니다/.test(ko.note?.text ?? '') && !/휩니다/.test(ko.note?.text ?? 'x') && !/덜 휨/.test(ko.cell ?? 'x'),
      se);
  }

  // ---- UR: a clean-up that removes conditions' faces (version 16 section 9, batch 14): the refusal names each condition,
  // a condition left with no face is named and the take-out is not offered, a force says where its total goes; once that
  // condition is gone, the faces are taken out and the change applied as one Undo step, which Undo takes back ----
  {
    let plate = null;
    try {
      plate = JSON.parse(execFileSync(process.env.PYTHON ?? 'python3', ['-c', ['import sys, json', 'sys.path[:0] = [".", "../_support"]',
        'import test_studio_cad_defeature as D', 'doc, n = D.plate()', 'side = "body3/extrude2/sketch1/side/"',
        'doc["conditions"] = [',
        ' {"id": "bc90", "kind": "convection", "coefficient": 10, "ambient_kelvin": 300, "unresolved": [], "faces": [side + "left", "body3/fillet18/round/e19", "body3/hole11/sketch10/wall/p10"]},',
        ' {"id": "bc91", "kind": "fixed_temperature", "kelvin": 320, "unresolved": [], "faces": ["body3/chamfer22/bevel/e23"]},',
        ' {"id": "bc92", "kind": "force", "fx": 0, "fy": -100, "fz": 0, "unresolved": [], "faces": [side + "right", "body3/hole13/sketch12/wall/p12"]}]',
        'doc["next_id"] = 100', 'sys.stdout.write(json.dumps(doc))'].join('\n')],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'}));
    } catch (e) { plate = null; }
    const result = {made: !!plate};
    for (const lang of plate ? ['en', 'ko'] : []) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'plate.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: plate}))});
      await tab.waitForSelector('#cad-prep-kind', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      const r = result[lang] = {};
      const faces = () => tab.evaluate(() => document.querySelectorAll('#cad-face-list button[aria-pressed="true"]').length);
      const count = async id => { await tab.evaluate(id => document.querySelector(`fieldset[data-condition="${id}"] button`)?.click(), id); await tab.waitForTimeout(400); return faces(); };
      const refused = async () => {
        await tab.selectOption('#cad-prep-kind', 'defeature').catch(() => {}); await tab.waitForTimeout(500);
        for (const [k, v] of [['holes', '4'], ['fillets', '1.5'], ['chamfers', '1.5']]) await tab.fill(`#cad-defeature-${k}`, v).catch(() => {});
        await tab.click('#cad-prep-preview').catch(() => {});
        await tab.waitForSelector('#cad-preview-bar[data-state=refused], #cad-preview-bar[data-state=shown]', {timeout: 120000}).catch(() => {});
        return tab.evaluate(() => ({state: document.getElementById('cad-preview-bar')?.dataset.state ?? null, text: document.getElementById('cad-preview-text')?.textContent ?? null,
          notes: [...document.querySelectorAll('#cad-unresolved-conditions p')].map(p => [p.className, p.textContent]),
          buttons: [...document.querySelectorAll('#cad-unresolved-conditions button')].map(b => [b.id, b.textContent, b.disabled])})); };
      r.first = await refused();
      await tab.click('#cad-unresolved-select').catch(() => {}); await tab.waitForTimeout(600);
      r.selected = await faces();
      if (lang === 'en') {
        // the fixed temperature on the chamfer deleted, the faces are taken out and the clean-up applied in one step
        await tab.click('#cad-preview-cancel').catch(() => {});
        await tab.click('fieldset[data-condition="bc91"] button[data-delete-condition="bc91"]').catch(() => {});
        await tab.waitForFunction(() => !document.querySelector('fieldset[data-condition="bc91"]'), null, {timeout: 60000}).catch(() => {});
        await tab.waitForTimeout(1500);
        r.second = await refused();
        r.before = {bc90: await count('bc90'), bc92: await count('bc92')};
        await tab.click('#cad-unresolved-apply').catch(() => {});
        await tab.waitForFunction(() => !document.getElementById('cad-preview-bar') && document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 120000}).catch(() => {});
        await tab.waitForTimeout(1500);
        r.applied = {status: await tab.evaluate(() => document.getElementById('file-status')?.textContent ?? ''), undo: await tab.getAttribute('#undo-edit', 'title').catch(() => null),
          tree: await tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind="defeature"]')].length), bc90: await count('bc90'), bc92: await count('bc92')};
        await tab.click('#undo-edit').catch(() => {});
        await tab.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 120000}).catch(() => {});
        await tab.waitForTimeout(1500);
        r.undone = {tree: await tab.evaluate(() => [...document.querySelectorAll('#cad-feature-tree li[data-kind="defeature"]')].length), bc90: await count('bc90'), bc92: await count('bc92')};
      }
      await tab.close();
    }
    const en = result.en ?? {}, ko = result.ko ?? {};
    const notes = x => (x?.notes ?? []).map(n => n[0]).join(' ');
    check('UR a clean-up that removes conditions\' faces names them; a condition left empty blocks the take-out; a force says where its total goes; the take-out applies in one Undo step, in English and Korean',
      result.made && en.first?.state === 'refused'
      && en.first.text === 'This change removes 4 faces that conditions use: 2 of convection (bc90), 1 of fixed temperature (bc91), 1 of force (bc92). Change it so that these faces stay, or take them out of the conditions first.'
      && notes(en.first) === 'cad-unresolved-empty cad-unresolved-total'
      && en.first.notes[0][1] === 'They cannot be taken out: bc91 would have no face left. Delete it or give it other faces first, or change the edit so that the faces stay.'
      && en.first.notes[1][1] === 'bc92 is a force, a total over its faces: taken out, its whole total falls on its remaining 1 face.'
      && JSON.stringify(en.first.buttons) === JSON.stringify([['cad-unresolved-select', 'Select these faces', false], ['cad-unresolved-apply', 'Take them out of the conditions and apply', true]])
      && en.selected === 4 && ko.selected === 4
      && ko.first?.text === '이 변경은 조건이 쓰는 면 4개를 없앱니다: 대류(bc90) 2개, 고정 온도(bc91) 1개, 힘(bc92) 1개. 이 면들이 남도록 변경을 바꾸거나, 먼저 조건에서 빼세요.'
      && ko.first.notes[0][1] === '면을 뺄 수 없습니다: bc91에 남는 면이 없게 됩니다. 먼저 지우거나 다른 면을 주거나, 면이 남도록 편집을 바꾸세요.'
      && ko.first.notes[1][1] === 'bc92은(는) 면 전체에 걸리는 합력이므로, 면을 빼면 그 합력 전부가 남은 면 1개에 걸립니다.'
      && JSON.stringify(ko.first.buttons.map(b => b[1])) === JSON.stringify(['이 면들 고르기', '조건에서 빼고 적용'])
      && en.second?.state === 'refused' && notes(en.second) === 'cad-unresolved-total' && en.second.buttons?.[1]?.[2] === false
      && en.before?.bc90 === 3 && en.before.bc92 === 2
      && /^Add small-feature removal, taking 3 faces out of conditions: done\.$/.test(en.applied?.status ?? '') && en.applied.undo === 'Undo: Add small-feature removal, taking 3 faces out of conditions'
      && en.applied.tree === 1 && en.applied.bc90 === 1 && en.applied.bc92 === 1
      && en.undone?.tree === 0 && en.undone.bc90 === 3 && en.undone.bc92 === 2, result);
  }

  // ---- AF: a file added to an open assembly (IA7, then IA1 again beside itself, then an IGES box), Undo and Redo of an
  // add, and an open part made into a new assembly with a file, whose one Undo step leaves the part alone, in English and the add's notice in Korean ----
  {
    const S10 = new URL('../../tests/simcase/data/cad_step/stage10/', import.meta.url).pathname;
    let iges = null;
    try {
      iges = JSON.parse(execFileSync(process.env.PYTHON ?? 'python3', ['-c', 'import json\nfrom cad_iges_cards import box\nprint(json.dumps(box()[0]))'],
        {cwd: new URL('../../tests/simcase/', import.meta.url).pathname, encoding: 'utf8'}));
    } catch (e) { iges = null; }
    const igesPath = join(out, 'af-box.igs'); if (iges) await writeFile(igesPath, iges);
    const af = {cards: !!iges};
    const page = async lang => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      return tab;
    };
    const idle = tab => tab.waitForFunction(() => document.getElementById('mp-messages')?.dataset.m3State === 'checked', null, {timeout: 180000}).catch(() => {});
    const insts = tab => tab.evaluate(() => [...document.querySelectorAll('li[data-instance]')].map(l => l.dataset.instance));
    const status = tab => tab.evaluate(() => document.getElementById('file-status')?.textContent ?? null);
    const through = async (tab, file, way) => {
      await tab.setInputFiles('#step-file', file);
      const opened = await tab.waitForSelector('#cad-step-dialog[open]', {timeout: 180000}).then(() => true).catch(() => false);
      if (!opened) return {opened, status: await status(tab)};
      const words = await tab.evaluate(() => document.getElementById('cad-step-way')?.innerText ?? null);
      if (way) await tab.check(`#cad-step-way input[value=${way}]`).catch(e => errors.push('AF way ' + e));
      const go = await tab.evaluate(() => document.getElementById('cad-step-import')?.textContent ?? null);
      await tab.click('#cad-step-import'); await tab.waitForTimeout(1500); await idle(tab); await tab.waitForTimeout(1000);
      return {opened, words, go, status: await status(tab), insts: await insts(tab), undo: await tab.getAttribute('#undo-edit', 'title')};
    };
    {
      const tab = await page('en');
      af.open = await through(tab, S10 + 'ia1_two_levels.step', 'assembly');
      af.button = await tab.evaluate(() => document.getElementById('cad-assembly-add-file')?.textContent ?? null);
      af.add = await through(tab, S10 + 'ia7_root_solid.step', 'assembly');
      await tab.click('#undo-edit'); await tab.waitForTimeout(1500); await idle(tab); af.undone = await insts(tab);
      await tab.click('#redo-edit'); await tab.waitForTimeout(1500); await idle(tab); af.redone = await insts(tab);
      af.again = await through(tab, S10 + 'ia1_two_levels.step', 'assembly');
      if (iges) af.iges = await through(tab, igesPath, null);
      await tab.screenshot({path: join(out, 'af-added.png')});
      await tab.close();
    }
    {
      const tab = await page('en');
      await through(tab, new URL('../../tests/simcase/data/cad_step/box_mm.step', import.meta.url).pathname, null);
      af.part = await insts(tab);
      af.combine = await through(tab, S10 + 'ia7_root_solid.step', 'assembly');
      await tab.click('#undo-edit'); await tab.waitForTimeout(1500); await idle(tab); af.combineUndone = await insts(tab);
      af.combineUndoNext = await tab.evaluate(() => document.getElementById('undo-edit')?.disabled ?? null);
      await tab.close();
    }
    {
      const tab = await page('ko');
      await through(tab, S10 + 'ia1_two_levels.step', 'assembly');
      af.ko = await through(tab, S10 + 'ia7_root_solid.step', 'assembly');
      await tab.close();
    }
    const added = 'Added ia7_root_solid.step to the assembly: 2 part definitions and 2 instances. Each new instance is held by a fixed constraint where the file places it; a fixed constraint holds its place and is no structural support. Delete it to place the instance by mates.';
    check('AF a file is added to an open assembly and undone in one step; the same file again is set beside itself; an IGES box is added as a part; an open part and a file make a new assembly whose one Undo step leaves the part alone; the notice in Korean',
      af.cards && JSON.stringify(af.open.insts) === '["inst4","inst6","inst8"]' && af.button === 'Add part from file…'
      && af.add.go === 'Add to the assembly' && /^Add as\n/.test(af.add.words ?? '') && af.add.status === added
      && JSON.stringify(af.add.insts) === '["inst4","inst6","inst8","inst12","inst15"]' && af.add.undo === 'Undo: Add ia7_root_solid.step to the assembly'
      && JSON.stringify(af.undone) === '["inst4","inst6","inst8"]' && JSON.stringify(af.redone) === JSON.stringify(af.add.insts)
      && /0 part definitions and 3 instances/.test(af.again.words ?? '') && af.again.insts?.length === 8
      && /pin_a \(inst19\) is set 4\.4 mm beside pin_a \(inst4\) along x: the file would put it exactly on it\./.test(af.again.status ?? '')
      && /block_1 \(inst23\) is set 33 mm beside block_1 \(inst8\) along x/.test(af.again.status ?? '')
      && af.iges?.insts?.length === 9 && /^Added .*af-box\.igs to the assembly/.test(af.iges?.status ?? '')
      && af.part?.length === 0 && af.combine.go === 'Make the assembly' && /This part and the file as a new assembly/.test(af.combine.words ?? '')
      && af.combine.status === added && af.combine.insts?.length === 3 && af.combineUndone?.length === 1
      && JSON.stringify(af.combineUndone) === '["inst5"]' && af.combineUndoNext === true
      && /^ia7_root_solid\.step을\(를\) 조립체에 더했습니다/.test(af.ko?.status ?? '') && af.ko?.insts?.length === 5,
      af);
  }

  // ---- NF: a pressure on a hemisphere's dome counted by its net force (version 16 section 16, net_force): at a 2 mm
  // mesh and a 0.5 mm curve tolerance the base circle's polygon loses about 2.6 % of the force meant, pi R^2 p along
  // the axis (78.54 N for 1 MPa on R 5 mm), and Results says so after the conditions, in English and Korean ----
  {
    const R = 5, k = (id, kind, f) => ({id, kind, ...f});
    const dome = {format: 'openphysics-cad', version: 16, name: 'Dome', unit: 'mm', next_id: 20, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'o', xy: [0, 0]}, {id: 'a', xy: [R, 0]}, {id: 'b', xy: [0, R]}],
        lines: [{id: 'loa', start: 'o', end: 'a'}, {id: 'lbo', start: 'b', end: 'o'}], arcs: [{id: 'aab', center: 'o', start: 'a', end: 'b'}], circles: [],
        constraints: [k('kox', 'coordinate', {point: 'o', axis: 'x', value: 0}), k('koy', 'coordinate', {point: 'o', axis: 'y', value: 0}),
          k('kax', 'coordinate', {point: 'a', axis: 'x', value: R}), k('kay', 'coordinate', {point: 'a', axis: 'y', value: 0}),
          k('kbx', 'coordinate', {point: 'b', axis: 'x', value: 0})]},
        {op: 'revolve', id: 'revolve2', sketch: 'sketch1', body: 'body3', operation: 'new', axis: 'y', angle: 360, flip: false}],
      materials: [{id: 'mat1', name: 'M', thermal_conductivity: 100, young_modulus: 7e10, poisson_ratio: 0.3}], bodies: [{body: 'body3', material: 'mat1'}],
      interfaces: [], conditions: [], studies: [{id: 'study1', name: 'Dome', kind: 'structural', mesh: {h_mm: 2, curve_tolerance_mm: 0.5}}]};
    const nf = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      const table = await tab.evaluate(async d => (await (await fetch('/api/model3d/cad/replay', {method: 'POST', headers: {'content-type': 'application/json'}, body: JSON.stringify({doc: d})})).json()).bodies?.[0]?.face_table ?? [], dome);
      const ref = kind => table.find(f => f.surface === kind)?.reference;
      const doc = {...dome, conditions: [{id: 'bc1', kind: 'fixed', faces: [ref('plane')], unresolved: []}, {id: 'bc2', kind: 'pressure', pa: 1e6, faces: [ref('sphere')], unresolved: []}]};
      await tab.setInputFiles('#session-file', {name: `dome-${lang}.json`, mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).catch(() => {});
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForSelector('#cad-results li[data-net-force]', {timeout: 300000}).catch(() => {});
      nf[lang] = await tab.evaluate(() => [...document.querySelectorAll('#cad-results li[data-net-force]')].map(li => [li.dataset.netForce, li.textContent]));
      nf[`${lang}Conditions`] = await tab.evaluate(() => document.querySelectorAll('#cad-results li[data-condition="bc2"]').length);
      if (lang === 'en') await tab.screenshot({path: join(out, 'nf-net-force.png')});
      await tab.close();
    }
    check('NF a pressure on a dome: the net force the mesh pushes with against the 78.54 N meant, its difference as a share of the force meant, and both remedies, in English and Korean',
      nf.en?.length === 1 && nf.en[0][0] === 'bc2' && nf.enConditions === 0
      && /^bc2 \(pressure\): on its round faces the mesh pushes with a net [\d.]+ N where 78\.54 N was meant; the two forces differ by [\d.]+ N \(2\.\d % of the force meant\)\. A smaller curve tolerance for the mesh, or curved elements, make it smaller\.$/.test(nf.en[0][1])
      && nf.ko?.length === 1 && /^bc2\(압력\): 둥근 면에서 메시가 미는 합력은 [\d.]+ N, 뜻한 합력은 78\.54 N입니다\. 두 힘의 차이는 [\d.]+ N\(뜻한 힘의 2\.\d %\)입니다\. 메시의 곡선 허용 오차를 줄이거나 곡선 요소를 쓰면 줄어듭니다\.$/.test(nf.ko[0][1]),
      nf);
  }

  // ---- OM: a study with its own mesh (version 15 section 5): its run reads as the current model's whatever the Volume
  // mesh form shows, and changing the study's mesh lists it as earlier with "changed: mesh" ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const face = side => `body3/extrude2/sketch1/${side}`;
    const bar = {format: 'openphysics-cad', version: 16, name: 'Bar', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [20, 0]}, {id: 'c', xy: [20, 10]}, {id: 'd', xy: [0, 10]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('width', 'length', {line: 'bottom', value: 20}), k('height', 'length', {line: 'right', value: 10})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 5, flip: false}],
      materials: [{id: 'mat90', name: 'Aluminium', thermal_conductivity: 167, young_modulus: 7e10, poisson_ratio: 0.33}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: [face('side/left')], unresolved: []},
        {id: 'bc94', kind: 'force', fx: 1000, fy: 0, fz: 0, faces: [face('side/right')], unresolved: []}],
      studies: [{id: 'study95', name: 'Tension', kind: 'structural', mesh: {h_mm: 4, curve_tolerance_mm: 1}}]};
    const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
    tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
    tab.on('pageerror', e => errors.push(String(e)));
    await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
    await tab.setInputFiles('#session-file', {name: 'study-mesh.json', mimeType: 'application/json',
      buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: bar}))});
    await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).catch(() => {});
    const form = async h => { await tab.fill('#cad-mesh-form [name=mesh-size-mm]', h).catch(() => {}); await tab.press('#cad-mesh-form [name=mesh-size-mm]', 'Tab').catch(() => {}); await tab.waitForTimeout(800); };
    const state = () => tab.evaluate(() => ({summary: [...document.querySelectorAll('#cad-results details')].at(-1)?.querySelector('summary')?.textContent ?? '',
      none: /No result of the current model yet/.test(document.querySelector('#cad-results')?.textContent ?? ''),
      stale: document.querySelector('#canvas')?.textContent?.includes('earlier version of the model') ?? false}));
    await form('7');
    await tab.click('#cad-study-run-button').catch(() => {});
    await tab.waitForSelector('#cad-results .cad-structure-results', {timeout: 300000}).catch(() => {});
    await tab.waitForTimeout(1500);
    const sm = {ran: await state()};
    await form('9');
    sm.formChanged = await state();
    await tab.click('#cad-study-list button[data-study="study95"]').catch(() => {}); await tab.waitForTimeout(500);
    await tab.fill('#cad-mesh-mesh-h', '3').catch(() => {});
    await tab.click('#cad-study-form button[type=submit]').catch(() => {}); await tab.waitForTimeout(1500);
    sm.studyChanged = await state();
    await tab.screenshot({path: join(out, 'sm-study-mesh.png')});
    await tab.close();
    check('OM a study with its own mesh: its run reads as current whatever Volume mesh shows; its mesh changed, the run is earlier with "changed: mesh"',
      /· current model$/.test(sm.ran.summary) && !sm.ran.none && !sm.ran.stale
      && /· current model$/.test(sm.formChanged.summary) && !sm.formChanged.none
      && /· earlier model \(changed: mesh\)$/.test(sm.studyChanged.summary) && sm.studyChanged.none,
      sm);
  }

  // ---- FP: the natural-frequencies study in the panel (version 17 sections 2 and 3): added at second order with 6 modes,
  // its notes before a run (a body without density, a body without support, a pressure, a symmetry plane), Materials
  // marking the density field, the kind changed to structural and back with the count, undo, the count, bodies and mesh
  // applied, in English and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const rect = (id, x, w, p) => { const n = ['a', 'b', 'c', 'd'].map(s => p + s), xy = [[x, 0], [x + w, 0], [x + w, 10], [x, 10]];
      const l = [[p + '1', n[0], n[1]], [p + '2', n[1], n[2]], [p + '3', n[2], n[3]], [p + '4', n[3], n[0]]];
      return {op: 'sketch', id, plane: 'XY', points: n.map((id, i) => ({id, xy: xy[i]})), lines: l.map(([id, start, end]) => ({id, start, end})), arcs: [], circles: [],
        constraints: [k(p + 'x', 'coordinate', {point: n[0], axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: n[0], axis: 'y', value: 0}),
          k(p + 'h1', 'horizontal', {line: l[0][0]}), k(p + 'v1', 'vertical', {line: l[1][0]}), k(p + 'h2', 'horizontal', {line: l[2][0]}), k(p + 'v2', 'vertical', {line: l[3][0]}),
          k(p + 'w', 'length', {line: l[0][0], value: w}), k(p + 'h', 'length', {line: l[1][0], value: 10})]}; };
    const extrude = (id, sketch, body) => ({op: 'extrude', id, sketch, body, operation: 'new', depth: 5, flip: false});
    // two boxes apart: body3 held and steel; body6 brass without density or elastic values, unheld, under a pressure
    const doc = {format: 'openphysics-cad', version: 17, name: 'Two parts', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [rect('sketch1', 0, 20, 'a'), extrude('extrude2', 'sketch1', 'body3'), rect('sketch4', 30, 10, 'b'), extrude('extrude5', 'sketch4', 'body6')],
      materials: [{id: 'mat8', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3}, {id: 'mat9', name: 'Brass', thermal_conductivity: 100}],
      bodies: [{body: 'body3', material: 'mat8'}, {body: 'body6', material: 'mat9'}], interfaces: [],
      conditions: [{id: 'bc10', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []},
        {id: 'bc11', kind: 'symmetry', faces: ['body3/extrude2/sketch1/start'], unresolved: []},
        {id: 'bc12', kind: 'pressure', pa: 1e5, faces: ['body6/extrude5/sketch4/end'], unresolved: []}],
      studies: []};
    const fp = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'two-parts.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-new-kind', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      const panel = () => tab.evaluate(() => ({studies: [...document.querySelectorAll('#cad-study-list button[data-study]')].map(b => b.textContent),
        kind: document.getElementById('cad-study-kind')?.value ?? null, count: document.getElementById('cad-study-count')?.value ?? null,
        countShown: !(document.querySelector('.cad-study-count')?.hidden ?? true), order: document.getElementById('cad-study-order')?.value ?? null,
        shapeShown: !(document.getElementById('cad-study-shape-label')?.hidden ?? true), accelShown: !(document.getElementById('cad-study-acceleration')?.hidden ?? true),
        bodiesShown: !(document.getElementById('cad-study-bodies')?.hidden ?? true), meshShown: !(document.getElementById('cad-study-mesh')?.hidden ?? true),
        notes: [...document.querySelectorAll('#cad-study-modes-notes p')].map(p => { const c = p.cloneNode(true); c.querySelectorAll('button').forEach(b => b.remove()); return [p.dataset.note, c.textContent.trim()]; }),
        overflow: document.getElementById('cad-study-count')?.validity.rangeOverflow ?? null,
        orderNotes: [...document.querySelectorAll('#cad-study-order-notes p')].map(p => p.dataset.note),
        pending: document.getElementById('cad-study-order-pending')?.textContent ?? null,
        needed: [...document.querySelectorAll('#cad-materials input.cad-needed')].map(i => [i.closest('li')?.dataset.material, i.dataset.property, i.placeholder]),
        note: document.getElementById('cad-studies-note')?.textContent ?? '', undo: document.getElementById('undo-edit')?.title ?? ''}));
      const r = fp[lang] = {};
      await tab.selectOption('#cad-study-new-kind', 'modes'); await tab.click('#cad-study-add'); await tab.waitForTimeout(1200);
      r.added = await panel();
      if (lang === 'en') { await tab.evaluate(() => document.getElementById('cad-study-modes-notes')?.scrollIntoView({block: 'center'})); await tab.screenshot({path: join(out, 'fp-modes-panel.png')}); }
      const apply = async () => { await tab.click('#cad-study-form button[type=submit]'); await tab.waitForTimeout(1200); };
      // the kind changed to structural and back: the count is set again in the same edit
      await tab.selectOption('#cad-study-kind', 'structural'); await apply(); r.structural = await panel();
      await tab.selectOption('#cad-study-kind', 'modes'); await apply(); r.back = await panel();
      await tab.click('#undo-edit'); await tab.waitForTimeout(1200); r.undone = await panel();
      await tab.click('#redo-edit'); await tab.waitForTimeout(1200); r.redone = await panel();
      // the count, a body left out and the study's mesh, in one Apply
      await tab.fill('#cad-study-count', '12');
      await tab.click('#cad-study-bodies input[data-body="body6"]').catch(() => {});
      await tab.fill('#cad-mesh-mesh-h', '3'); await apply(); r.edited = await panel();
      // 41: the field's own range (max 40, as the time steps' field) holds the form back; the study keeps 12
      await tab.fill('#cad-study-count', '41'); await apply(); r.refused = await panel();
      await tab.close();
    }
    const en = fp.en ?? {}, ko = fp.ko ?? {}, a = en.added ?? {};
    const keys = n => (n ?? []).map(x => x[0]);
    check('FP the natural-frequencies study in the panel: added with 6 modes at second order, its count, bodies and mesh but no curved edges or acceleration; notes on the missing properties, the unheld body, the pressure and the symmetry plane; Materials marks the fields; structural and back keep the count and say nothing of dropped entries; undo and redo; count, bodies and mesh applied; 41 refused; in English and Korean',
      /· Natural frequencies · 6 lowest modes · second order$/.test(a.studies?.[0] ?? '') && a.kind === 'modes' && a.count === '6' && a.countShown && a.order === '2'
      && a.bodiesShown && a.meshShown && !a.shapeShown && !a.accelShown
      && JSON.stringify(keys(a.notes)) === JSON.stringify(['properties', 'support', 'loads', 'symmetry'])
      && /Missing: body6 \(Brass\): Young's modulus, Poisson's ratio, density\.$/.test(a.notes[0][1]) && /body6 has none, so the run is refused/.test(a.notes[1][1])
      && a.needed?.length === 3 && a.needed.every(([m]) => m === 'mat9') && /^needed by /.test(a.needed[0][2])
      && en.structural?.kind === 'structural' && !en.structural.countShown && en.back?.kind === 'modes' && en.back.count === '6'
      // an applied kind change drops nothing, so nothing is said about dropped entries (to structural and back to modes)
      && ['en', 'ko'].every(l => fp[l]?.structural?.note === '' && fp[l]?.back?.note === '' && fp[l]?.edited?.note === '')
      && en.undone?.kind === 'structural' && en.redone?.kind === 'modes'
      && /12 lowest modes/.test(en.edited?.studies?.[0] ?? '') && en.edited.count === '12' && !en.edited.notes.some(n => n[0] === 'properties' || n[0] === 'support')
      && /12 lowest modes/.test(en.refused?.studies?.[0] ?? '') && en.refused.overflow === true && !en.edited.overflow
      && /· 고유 진동수 · 가장 낮은 모드 6개 · 2차$/.test(ko.added?.studies?.[0] ?? '') && JSON.stringify(keys(ko.added?.notes)) === JSON.stringify(keys(a.notes))
      && /^고유 진동수에는/.test(ko.added?.notes?.[0]?.[1] ?? ''),
      fp);
  }

  // ---- FQ: natural frequencies (version 17 section 7), Studio's view of a cad-modes-v1 record. Until the server's
  // solve and the version 17 reader land, the record is written in the page from section 4 on the mesh of a real
  // structural run: a steel cantilever 40 × 6 × 4 mm held at x = 0, at order 2; its frequencies and shapes are the
  // Euler-Bernoulli beam's, a torsion and an axial mode (not a modes solve). Its table, the shape drawn still and
  // moving, the motion stopped when another result takes the view, reduced motion, and the words in English and Korean ----
  {
    const L = 40, H = 6, D = 4, k = (id, kind, f) => ({id, kind, ...f});
    const beam = {format: 'openphysics-cad', version: 16, name: 'Cantilever', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY', points: [{id: 'a', xy: [0, 0]}, {id: 'b', xy: [L, 0]}, {id: 'c', xy: [L, H]}, {id: 'd', xy: [0, H]}],
        lines: [{id: 'bottom', start: 'a', end: 'b'}, {id: 'right', start: 'b', end: 'c'}, {id: 'top', start: 'c', end: 'd'}, {id: 'left', start: 'd', end: 'a'}], arcs: [], circles: [],
        constraints: [k('origin', 'origin', {point: 'a'}), k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}),
          k('v2', 'vertical', {line: 'left'}), k('w', 'length', {line: 'bottom', value: L}), k('h', 'length', {line: 'right', value: H})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: D, flip: false}],
      materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/left'], unresolved: []}],
      studies: [{id: 'study95', name: 'Frequencies', kind: 'structural', element_order: 2}]};
    // the record of section 4 from a structural record: the beam's modes and shapes, the stress maps dropped
    const toModes = (r, dims) => {
      const [L, H, D] = dims, E = 2e11, RHO = 7850, NU = 0.3;
      const bytes = t => Uint8Array.from(atob(t), c => c.charCodeAt(0));
      const f8 = t => new Float64Array(bytes(t).buffer), u4 = t => new Uint32Array(bytes(t).buffer), f4 = t => new Float32Array(bytes(t).buffer);
      const pack = (a, T) => { const b = new Uint8Array(new T(a).buffer); let s = ''; for (let i = 0; i < b.length; i += 0x8000) s += String.fromCharCode(...b.subarray(i, i + 0x8000)); return btoa(s); };
      const f = r.field, s = r.surface, n = f8(f.nodes_m).map(x => x * 1e3), pairs = u4(f.quadratic_edges), N = n.length / 3, all = [];
      for (let i = 0; i < N; i++) all.push([n[3 * i], n[3 * i + 1], n[3 * i + 2]]);
      for (let e = 0; e < pairs.length / 2; e++) { const a = pairs[2 * e], b = pairs[2 * e + 1]; all.push([0, 1, 2].map(c => (n[3 * a + c] + n[3 * b + c]) / 2)); }
      const sp = f4(s.positions), surf = [];
      for (let i = 0; i < sp.length / 3; i++) surf.push([0, 1, 2].map(c => sp[3 * i + c] * 1e3 + s.origin_m[c] * 1e3));
      const BL = [1.87510407, 4.69409113], SIG = BL.map(b => (Math.cosh(b) + Math.cos(b)) / (Math.sinh(b) + Math.sin(b)));
      const w = (x, m) => { const b = BL[m] * x / L; return Math.cosh(b) - Math.cos(b) - SIG[m] * (Math.sinh(b) - Math.sin(b)); };
      const A = H * D * 1e-6, mass = RHO * H * D * L * 1e-9, modes = [];
      for (const m of [0, 1]) for (const axis of [2, 1]) {
        const I = (axis === 2 ? H * D ** 3 : D * H ** 3) / 12 * 1e-12;
        modes.push({hz: BL[m] ** 2 / (2 * Math.PI * (L * 1e-3) ** 2) * Math.sqrt(E * I / (RHO * A)), kind: ['bend', m, axis], share: [0.6131, 0.1883][m]});
      }
      modes.push({hz: 1 / (4 * L * 1e-3) * Math.sqrt(E / (2 * (1 + NU)) / RHO) * 0.62, kind: ['torsion'], share: 0});
      modes.push({hz: 1 / (4 * L * 1e-3) * Math.sqrt(E / RHO), kind: ['axial'], share: 8 / Math.PI ** 2});
      modes.sort((a, b) => a.hz - b.hz);
      const shape = (kind, p) => { const [x, y0, z0] = p, y = y0 - H / 2, z = z0 - D / 2, u = [0, 0, 0];
        if (kind[0] === 'bend') u[kind[2]] = w(x, kind[1]);
        else if (kind[0] === 'torsion') { const t = Math.sin(Math.PI * x / (2 * L)); u[1] = -z * t; u[2] = y * t; }
        else u[0] = Math.sin(Math.PI * x / (2 * L));
        return u; };
      const fs = [], ss = [], values = [];
      for (const m of modes) {
        let uf = all.flatMap(p => shape(m.kind, p)), us = surf.flatMap(p => shape(m.kind, p));
        let big = 0; for (let i = 0; i < uf.length; i += 3) big = Math.max(big, Math.hypot(uf[i], uf[i + 1], uf[i + 2]));
        let j = 0; for (let i = 0; i < uf.length; i++) if (Math.abs(uf[i]) > Math.abs(uf[j])) j = i;
        const sgn = uf[j] < 0 ? -1 : 1; uf = uf.map(x => sgn * x / big); us = us.map(x => sgn * x / big);
        fs.push(pack(uf, Float64Array)); ss.push(pack(us, Float32Array));
        const eff = [0, 0, 0]; if (m.kind[0] === 'bend') eff[m.kind[2]] = m.share * mass; else if (m.kind[0] === 'axial') eff[0] = m.share * mass;
        values.push({frequency_hz: m.hz, relative_residual: 2.1e-12, relative_rounding: 3.4e-13, effective_mass_kg: eff});
      }
      const doc = JSON.parse(JSON.stringify(r.document)); doc.version = 17;
      doc.studies = [{id: 'study95', name: 'Frequencies', kind: 'modes', count: values.length, element_order: 2}];
      doc.conditions.push({id: 'bc92', kind: 'pressure', pa: 1e6, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []});
      const field = Object.fromEntries(Object.entries(f).filter(([key]) => !['displacement_m', 'von_mises_pa', 'principal_stress_pa', 'nodal_stress'].includes(key)));
      field.mode_shapes = fs;
      const drop = ['displacement', 'von_mises', 'principal_max', 'principal_min', 'von_mises_min', 'von_mises_max', 'principal_min_min', 'principal_max_max', 'stress_reading'];
      const surface = Object.fromEntries(Object.entries(s).filter(([key]) => !drop.includes(key))); surface.mode_shapes = ss;
      return {result: 'cad-modes-v1', run: r.run, document: doc, study: 'study95', settings: r.settings, mesh_key: r.mesh_key, mesh: r.mesh, versions: r.versions,
        values: {modes: values, mass_kg: mass, bodies: {body3: {volume_mm3: L * H * D, mass_kg: mass}}, unused_loads: ['bc92']}, maps: 'kept', field, surface};
    };
    const fq = {};
    for (const [lang, reduce] of [['en', false], ['ko', false], ['en', true]]) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}, reducedMotion: reduce ? 'reduce' : 'no-preference'});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'cantilever.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: beam}))});
      await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).catch(() => {});
      // the structural run in the page, its record rewritten here, the modes record handed back to the page
      const ran = await tab.evaluate(async doc => {
        const post = await (await fetch('/api/model3d/cad/runs', {method: 'POST', headers: {'content-type': 'application/json'}, body: JSON.stringify({doc, study: 'study95', h_mm: 2})})).json();
        if (!post.ok) return {error: JSON.stringify(post).slice(0, 300)};
        let st;
        for (let i = 0; i < 1200; i++) { st = await (await fetch(`/api/model3d/cad/runs/${post.run}`)).json(); if (['done', 'refused', 'cancelled'].includes(st.status)) break; await new Promise(r => setTimeout(r, 250)); }
        return st.status === 'done' ? {record: st.record} : {error: st.status};
      }, beam);
      const made = ran.record ? await tab.evaluate(async record => {
        window.__modes = record; const M = await import('/workspace-assets/workspace-cad-modes.mjs');
        return {reads: M.isCadModesRecord(record), count: record.values.modes.length};
      }, toModes(ran.record, [L, H, D])) : {error: ran.error};
      // the record in the Results panel's place and the shape in the Graphics view
      const mount = () => tab.evaluate(async lang => {
        const V = await import('/workspace-assets/workspace-cad-modes-view.mjs'), C = await import('/workspace-assets/workspace-cad-centre.mjs');
        const word = (en, ko) => lang === 'ko' ? ko : en, state = window.__modesState ??= {}, record = window.__modes;
        let host = document.getElementById('fq-results');
        // the Settings pane, where the Results section shows a run (the run itself comes with the server's part)
        if (!host) { host = document.createElement('div'); host.id = 'fq-results'; document.getElementById('inspector').prepend(host); }
        const render = () => { host.replaceChildren(); V.mountModesResults(host, record, state, {word, render, title: word('Run 1 · Frequencies', '결과 1 · 진동수')}); };
        window.__modesRender = render; C.claimCentre({kind: 'modes', key: record.run, map: 'mode_1'}); render();
        await new Promise(r => setTimeout(r, 2000));
      }, lang);
      await mount();
      const look = () => tab.evaluate(() => ({rows: [...document.querySelectorAll('#fq-results .cad-modes-table tr')].map(tr => [...tr.cells].map(c => c.textContent)),
        notes: [...document.querySelectorAll('#fq-results .cad-modes-note')].map(p => [p.dataset.note, p.textContent]),
        head: document.querySelector('#canvas .cad-result-head, #canvas header, #canvas h4')?.textContent ?? document.querySelector('#canvas')?.textContent.slice(0, 120),
        canvas: !!document.querySelector('#canvas canvas.cad-modes-map-canvas'), size: document.querySelector('#canvas .cad-modes-size')?.textContent ?? '',
        bar: [...document.querySelectorAll('#canvas *')].some(e => /Relative displacement|상대 변위/.test(e.textContent) && e.children.length < 6),
        reduced: document.querySelector('#canvas .cad-modes-reduced')?.textContent ?? null, moveDisabled: document.querySelector('input[id^="cad-modes-moving-"]')?.disabled ?? null}));
      const r = fq[`${lang}${reduce ? '-reduce' : ''}`] = {made, ...await look()};
      if (lang === 'en' && !reduce) await tab.screenshot({path: join(out, 'fq-modes-en.png')});
      if (!reduce) {
        // mode 2, moving: the drawn shape changes between frames; another result takes the view: no frame after
        await tab.evaluate(() => document.querySelector('#fq-results .cad-modes-table tr[data-mode="2"] button').click()); await tab.waitForTimeout(1500);
        await tab.evaluate(() => { const m = document.querySelector('input[id^="cad-modes-moving-"]'); m.checked = true; m.dispatchEvent(new Event('change')); }); await tab.waitForTimeout(300);
        const clip = await tab.evaluate(() => { const c = document.querySelector('#canvas canvas.cad-modes-map-canvas'); c.scrollIntoView({block: 'center'});
          const b = c.getBoundingClientRect(); return {x: b.x, y: Math.max(0, b.y), width: b.width, height: Math.min(b.height, innerHeight - Math.max(0, b.y))}; });
        const a = await tab.screenshot({clip}); await tab.waitForTimeout(350); const b = await tab.screenshot({clip});
        r.moving = await tab.evaluate(() => document.querySelector('#canvas canvas.cad-modes-map-canvas')?.dataset.moving);
        r.frames = Buffer.compare(a, b) !== 0;
        if (lang === 'ko') await tab.screenshot({path: join(out, 'fq-modes-ko-moving.png')});
        r.afterHandOver = await tab.evaluate(async () => { const C = await import('/workspace-assets/workspace-cad-centre.mjs'); C.claimCentre({kind: 'heat', key: 'other'});
          await new Promise(res => setTimeout(res, 300)); let frames = 0; const raf = window.requestAnimationFrame;
          window.requestAnimationFrame = f => { frames++; return raf(f); }; await new Promise(res => setTimeout(res, 500)); window.requestAnimationFrame = raf; return frames; });
      }
      await tab.close();
    }
    const en = fq.en ?? {}, ko = fq.ko ?? {}, rd = fq['en-reduce'] ?? {};
    check('FQ natural frequencies: a cad-modes-v1 record reads; its six modes with effective masses and sums, the load that took no part; the shape drawn coloured 0 to 1 with the words that its size is not a result; moving, stopped when another result takes the view; still under reduced motion; in English and Korean',
      en.made?.reads === true && en.rows?.length === 8 && en.rows[1][1] === '2,038.5 Hz' && en.rows[1][4] === '61.3 %' && en.rows[7][3] === '80.1 %' && /^Sum of the modes found/.test(en.rows[7][0])
      && en.notes?.some(([key, t]) => key === 'unused_loads' && /^Took no part: bc92\./.test(t)) && en.canvas && en.bar
      && /^The size of the motion is not a result: a mode has a shape and a frequency but no size of its own\./.test(en.size)
      && en.moving === 'true' && en.frames === true && en.afterHandOver === 0
      && ko.rows?.[0]?.[1] === '진동수' && /^움직임의 크기는 결과가 아닙니다/.test(ko.size ?? '') && ko.moving === 'true' && ko.afterHandOver === 0
      && rd.moveDisabled === true && /reduced motion/.test(rd.reduced ?? ''),
      fq);
  }

  // ---- FR: natural frequencies run for real (version 17): a steel cantilever 40 × 6 × 4 mm held at x = 0, its estimate,
  // its run through Run study, the table and the shapes from the server's record, a run cancelled, a sweep of the length,
  // and two bonded bodies held through their bond. The first two bending frequencies are checked against the
  // Euler-Bernoulli beam, f = (1.8751² / 2π L²) √(E I / ρ A) (2,038 Hz across the 4 mm and 3,057 Hz across the 6 mm;
  // the solid's are a little lower, by shear and rotary inertia), and the sweep's first frequency against its 1 / L² ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const box = (sketch, extrude, body, x, w, p) => [{op: 'sketch', id: sketch, plane: 'XY',
      points: [{id: p + 'a', xy: [x, 0]}, {id: p + 'b', xy: [x + w, 0]}, {id: p + 'c', xy: [x + w, 6]}, {id: p + 'd', xy: [x, 6]}],
      lines: [{id: p + 'bottom', start: p + 'a', end: p + 'b'}, {id: p + 'right', start: p + 'b', end: p + 'c'}, {id: p + 'top', start: p + 'c', end: p + 'd'}, {id: p + 'left', start: p + 'd', end: p + 'a'}],
      arcs: [], circles: [],
      constraints: [k(p + 'x', 'coordinate', {point: p + 'a', axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: p + 'a', axis: 'y', value: 0}),
        k(p + 'h1', 'horizontal', {line: p + 'bottom'}), k(p + 'v1', 'vertical', {line: p + 'right'}), k(p + 'h2', 'horizontal', {line: p + 'top'}), k(p + 'v2', 'vertical', {line: p + 'left'}),
        k(p + 'w', 'length', {line: p + 'bottom', value: w}), k(p + 'h', 'length', {line: p + 'right', value: 6})]},
      {op: 'extrude', id: extrude, sketch, body, operation: 'new', depth: 4, flip: false}];
    const steel = {id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3};
    const beam = {format: 'openphysics-cad', version: 17, name: 'Cantilever', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: box('sketch1', 'extrude2', 'body3', 0, 40, 'a'), materials: [steel], bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/aleft'], unresolved: []},
        {id: 'bc92', kind: 'pressure', pa: 1e6, faces: ['body3/extrude2/sketch1/side/aright'], unresolved: []}],
      studies: [{id: 'study95', name: 'Frequencies', kind: 'modes', count: 6, element_order: 2},
        {id: 'study96', name: 'Length', kind: 'sweep', study: 'study95', parameter: {kind: 'dimension', sketch: 'sketch1', constraint: 'aw'}, values: [30, 40]}]};
    // steel 0–20 mm and aluminium 20–40 mm, touching, so bonded; only the steel's end is held
    const pair = {format: 'openphysics-cad', version: 17, name: 'Bonded pair', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...box('sketch1', 'extrude2', 'body3', 0, 20, 'a'), ...box('sketch4', 'extrude5', 'body6', 20, 20, 'b')],
      materials: [steel, {id: 'mat91', name: 'Aluminium', thermal_conductivity: 167, density: 2700, young_modulus: 7e10, poisson_ratio: 0.33}],
      bodies: [{body: 'body3', material: 'mat90'}, {body: 'body6', material: 'mat91'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/aleft'], unresolved: []}],
      studies: [{id: 'study95', name: 'Frequencies', kind: 'modes', count: 6, element_order: 2}]};
    const fr = {};
    const open = async (doc, name) => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + '/workspace?fresh=1&lang=en'); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name, mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      fr[name] = {opened: await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false)};
      return tab;
    };
    const count = (tab, s) => tab.evaluate(s => document.querySelectorAll(s).length, s);
    const runAndWait = async (tab, selector) => {
      const n = await count(tab, selector), seen = new Set();
      await tab.click('#cad-study-run-button');
      for (let i = 0; i < 1200; i++) {
        await tab.waitForTimeout(250);
        const st = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''); if (st) seen.add(st);
        if ((await count(tab, selector)) > n) break;
      }
      await tab.waitForTimeout(1500);
      return [...seen];
    };
    const table = tab => tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results .cad-modes-results')].at(-1);
      return d ? {rows: [...d.querySelectorAll('.cad-modes-table tr')].map(tr => [...tr.cells].map(c => c.textContent)),
        mass: d.querySelector('.cad-modes-mass')?.textContent ?? '', notes: [...d.querySelectorAll('.cad-modes-note')].map(p => [p.dataset.note, p.textContent]),
        shapes: [...d.querySelectorAll('select')].at(-1)?.options.length ?? 0, canvas: !!document.querySelector('#canvas canvas.cad-modes-map-canvas'),
        head: document.querySelector('#canvas .cad-result-head')?.textContent ?? ''} : null; });
    const hz = cell => Number(String(cell ?? '').replace(/[^\d.]/g, ''));
    // the cantilever: estimate, run, table, shape 2 moving, a cancelled run, the sweep
    {
      const tab = await open(beam, 'cantilever.json'), r = fr['cantilever.json'];
      await tab.click('#cad-study-list button[data-study="study95"]').catch(() => {}); await tab.waitForTimeout(500);
      await tab.click('#cad-study-estimate').catch(() => {});
      await tab.waitForFunction(() => (document.querySelector('#cad-study-estimate-text')?.textContent ?? '') !== '', null, {timeout: 60000}).catch(() => {});
      r.estimate = await tab.evaluate(() => document.querySelector('#cad-study-estimate-text')?.textContent ?? '');
      r.progress = await runAndWait(tab, '#cad-results .cad-modes-results');
      r.run = await table(tab);
      await tab.screenshot({path: join(out, 'fr-modes-cantilever.png')});
      await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-modes-results')].at(-1)?.querySelector('.cad-modes-table tr[data-mode="2"] button')?.click());
      await tab.waitForTimeout(1500);
      r.second = await tab.evaluate(() => ({head: document.querySelector('#canvas .cad-result-head')?.textContent ?? '', canvas: !!document.querySelector('#canvas canvas.cad-modes-map-canvas')}));
      // a run cancelled at once: no record is added and the status says so
      const before = await count(tab, '#cad-results .cad-modes-results');
      await tab.click('#cad-study-run-button');
      await tab.waitForSelector('#cad-study-cancel', {timeout: 10000}).catch(() => {});
      await tab.click('#cad-study-cancel').catch(() => {});
      for (let i = 0; i < 240; i++) { await tab.waitForTimeout(250); if (!(await count(tab, '#cad-study-cancel'))) break; }
      await tab.waitForTimeout(800);
      r.cancelled = {added: (await count(tab, '#cad-results .cad-modes-results')) - before, status: await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? '')};
      // the sweep of the length, 30 and 40 mm
      await tab.click('#cad-study-list button[data-study="study96"]').catch(() => {}); await tab.waitForTimeout(500);
      r.sweepProgress = await runAndWait(tab, '#cad-results .cad-sweep-results');
      r.sweep = await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results .cad-sweep-results')].at(-1);
        return d ? {head: d.querySelector('.cad-sweep-head')?.textContent ?? '', cells: [...d.querySelectorAll('td')].map(x => x.textContent),
          statuses: [...d.querySelectorAll('tr[data-status]')].map(x => x.dataset.status), shown: d.querySelector('select')?.value ?? null,
          names: [...(d.querySelector('select')?.options ?? [])].map(o => [o.value, o.textContent])} : null; });
      await tab.screenshot({path: join(out, 'fr-modes-sweep.png')});
      await tab.close();
    }
    // the bonded pair
    {
      const tab = await open(pair, 'pair.json'), r = fr['pair.json'];
      await tab.click('#cad-study-list button[data-study="study95"]').catch(() => {}); await tab.waitForTimeout(500);
      r.notes = await tab.evaluate(() => [...document.querySelectorAll('#cad-study-modes-notes p')].map(p => p.dataset.note));
      r.progress = await runAndWait(tab, '#cad-results .cad-modes-results');
      r.run = await table(tab);
      await tab.close();
    }
    const c = fr['cantilever.json'] ?? {}, p = fr['pair.json'] ?? {}, rows = c.run?.rows ?? [];
    const beamF = t => 1.8751 ** 2 / (2 * Math.PI * 0.04 ** 2) * Math.sqrt(2e11 * t ** 2 / 12 / 7850);
    const f1 = hz(rows[1]?.[1]), f2 = hz(rows[2]?.[1]);
    fr.expected = {f1: beamF(0.004), f2: beamF(0.006)};
    check('FR natural frequencies run for real: the estimate, Run study, six modes from the record with the first two bending frequencies within 2 % of the beam (shear and rotary inertia lower), the unused pressure, the shape drawn and mode 2 chosen; a cancelled run adds nothing; a sweep of the length gives its first frequency by 1 / L²; two bonded bodies held through the bond run',
      c.opened && c.estimate !== '' && !!c.run && rows.length === 8 && Math.abs(f1 / beamF(0.004) - 1) < 0.02 && f2 < beamF(0.006) && f2 / beamF(0.006) > 0.97
      && c.run.notes.some(([key, t]) => key === 'unused_loads' && /bc92/.test(t)) && c.run.canvas && /· Mode 1 · 2,039/.test(c.run.head) && c.run.shapes === 7
      && /· Mode 2 · /.test(c.second?.head ?? '') && c.second.canvas
      && c.cancelled?.added === 0 && /^The run was cancelled\./.test(c.cancelled.status)
      && !!c.sweep && c.sweep.statuses.length === 2 && c.sweep.statuses.every(s => s === 'done') && c.sweep.shown === 'mode_1_hz'
      && Math.abs(hz(c.sweep?.cells?.[2]) / hz(c.sweep?.cells?.[8]) / (40 / 30) ** 2 - 1) < 0.02 && Math.abs(hz(c.sweep?.cells?.[8]) / hz(rows[1]?.[1]) - 1) < 1e-4
      && p.opened && !p.notes?.includes('support') && !!p.run && p.run.rows.length === 8 && /0\.005064 kg/.test(p.run.mass) && /0\.007536 kg/.test(c.run.mass),
      fr);
  }

  // ---- RS: a size set in the mesh field redraws the lines that show the run's settings (the steady heat's "Run settings
  // · h = …", the selected study's "run: …" placeholder), by Tab and by a click elsewhere, and the click still selects
  // what it pressed; in English and Korean ----
  {
    const doc = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_tension.document;
    const rs = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'tension.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-heat-run-settings', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      await tab.click('#cad-study-list button[data-study="study99"]').catch(() => {}); await tab.waitForTimeout(600);
      const read = () => tab.evaluate(() => ({line: document.getElementById('cad-heat-run-settings')?.textContent ?? null,
        placeholder: document.getElementById('cad-mesh-mesh-h')?.placeholder ?? null, focus: document.activeElement?.id ?? ''}));
      const r = rs[lang] = {before: await read()};
      // Tab out of the field: the lines follow, focus goes on to the curve tolerance
      await tab.fill('#cad-mesh-size', '3'); await tab.press('#cad-mesh-size', 'Tab'); await tab.waitForTimeout(600);
      r.tab = await read();
      // a click elsewhere leaves the field: the study button it pressed is still selected, and the lines follow
      await tab.fill('#cad-mesh-size', '4.5'); await tab.click('#cad-study-list button[data-study="study99"]'); await tab.waitForTimeout(800);
      r.click = await read();
      r.selected = await tab.evaluate(() => !!document.querySelector('#cad-study-list button[data-study="study99"][aria-pressed="true"], #cad-study-list button[data-study="study99"].selected, #cad-study-list [aria-current="true"]'));
      if (lang === 'en') await tab.screenshot({path: join(out, 'rs-run-settings.png')});
      await tab.close();
    }
    const en = rs.en ?? {}, ko = rs.ko ?? {};
    check('RS a size set in the mesh field redraws the run-settings lines: the steady heat\'s "Run settings · h = 3 mm" after Tab (focus on to the curve tolerance) and "h = 4.5 mm" after a click on the study, the study\'s placeholder "run: 3" then "run: 4.5"; in English and Korean',
      /· h = 3 mm/.test(en.tab?.line ?? '') && en.tab.focus === 'cad-mesh-curve-tolerance' && /· h = 4\.5 mm/.test(en.click?.line ?? '')
      && !/· h = (3|4\.5) mm/.test(en.before?.line ?? '')
      && (en.before?.placeholder === null || (en.tab.placeholder === 'run: 3' && en.click.placeholder === 'run: 4.5'))
      && /^실행 설정 · h = 3 mm/.test(ko.tab?.line ?? '') && /· h = 4\.5 mm/.test(ko.click?.line ?? ''),
      rs);
  }

  // ---- SWO: a sweep of steady heat runs (no base study) takes the steady heat's element order (version 16 section 28.1):
  // untouched, its estimate and run send no element_order, as before; with the steady heat at second order both send
  // element_order 2, the study panel says so, and the finished sweep's card reads "second order"; a structural study's
  // estimate never sends it; in English and Korean ----
  {
    const tension = JSON.parse(await readFile(new URL('../../tests/simcase/cad_structure_records.json', import.meta.url), 'utf8')).records.structural_tension.document;
    const doc = JSON.parse(JSON.stringify(tension));
    doc.conditions.push({id: 'bc85', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
      {id: 'bc86', kind: 'fixed_temperature', kelvin: 350, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []});
    doc.studies.push({id: 'study98', name: 'Widths', kind: 'sweep', parameter: {kind: 'dimension', sketch: 'sketch1', constraint: 'width'}, values: [20, 30]});
    doc.next_id = 100;
    doc.version = 16;      // a sweep is version 12, the steady heat's element order version 16 (section 28)
    const so = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      const sent = [];
      tab.on('request', q => { if (q.method() === 'POST' && /\/api\/model3d\/cad\/(runs|estimate)$/.test(q.url())) {
        try { const b = JSON.parse(q.postData() ?? '{}'); sent.push({route: q.url().split('/').pop(), study: b.study ?? null, order: b.element_order ?? null}); } catch {} } });
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'widths.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-heat-run-settings', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      await tab.fill('#cad-mesh-size', '4'); await tab.press('#cad-mesh-size', 'Tab'); await tab.waitForTimeout(600);
      const estimate = async id => { const n = sent.length;
        await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(500);
        await tab.click('#cad-study-estimate').catch(() => {});
        await tab.waitForFunction(n => document.getElementById('cad-study-estimate-text')?.textContent, n, {timeout: 60000}).catch(() => {});
        await tab.waitForTimeout(400); return sent.slice(n); };
      const r = so[lang] = {};
      r.untouched = await estimate('study98');
      r.lineFirst = await tab.evaluate(() => document.getElementById('cad-study-sweep-order')?.textContent ?? null);
      await tab.selectOption('#cad-heat-order', '2'); await tab.waitForTimeout(600);
      r.second = await estimate('study98');
      r.lineSecond = await tab.evaluate(() => document.getElementById('cad-study-sweep-order')?.textContent ?? null);
      r.structural = await estimate('study99');
      await tab.click('#cad-study-list button[data-study="study98"]').catch(() => {}); await tab.waitForTimeout(500);
      const n = sent.length;
      await tab.click('#cad-study-run-button').catch(() => {});
      await tab.waitForFunction(() => /Run \d+ of this model|이 모델의 결과 \d+/.test(document.getElementById('cad-study-run-status')?.textContent ?? ''), null, {timeout: 300000}).catch(() => {});
      await tab.waitForTimeout(800);
      r.run = sent.slice(n).filter(s => s.route === 'runs');
      r.status = await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? '');
      r.card = await tab.evaluate(() => [...document.querySelectorAll('article[data-study="study98"] p')].map(p => p.textContent));
      // a point of a sweep of steady heat runs is not run again from its table (it has no study to run it with)
      r.points = await tab.evaluate(async () => { for (const d of document.querySelectorAll('#cad-results details[data-run]')) d.open = true;
        await new Promise(res => setTimeout(res, 800));
        return [...document.querySelectorAll('.cad-sweep-results button[data-point]')].map(b => ({disabled: b.disabled, title: b.title})); });
      const before = sent.length;
      await tab.click('.cad-sweep-results button[data-point="0"]', {force: true, timeout: 3000}).catch(() => {}); await tab.waitForTimeout(800);
      r.afterPointClick = sent.slice(before).filter(s => s.route === 'runs').length;
      if (lang === 'en') await tab.screenshot({path: join(out, 'swo-sweep-order.png')});
      await tab.close();
    }
    const en = so.en ?? {}, ko = so.ko ?? {};
    const orders = list => (list ?? []).map(s => s.order);
    check('SWO a sweep of steady heat runs takes the steady heat\'s element order: untouched its estimate sends none, at second order the estimate and the run send 2 and the panel says so, a structural study\'s estimate sends none, the finished sweep\'s card reads "second order", its points are not run again from the table; in English and Korean',
      ['en', 'ko'].every(l => { const r = so[l] ?? {};
        return r.untouched?.length && orders(r.untouched).every(o => o === null) && r.second?.length && orders(r.second).every(o => o === 2)
          && r.structural?.length && orders(r.structural).every(o => o === null) && JSON.stringify(orders(r.run)) === '[2]'
          && (r.card ?? []).some(t => /h = 4 mm · (second order|2차)$/.test(t))
          && r.points?.length === 2 && r.points.every(p => p.disabled && p.title) && r.afterPointClick === 0; })
      && /^A sweep of the steady heat has no study to run a point with\.$/.test(en.points?.[0]?.title ?? '')
      && /^Each point is a steady heat run at first order/.test(en.lineFirst ?? '') && /^Each point is a steady heat run at second order/.test(en.lineSecond ?? '')
      && /2차 정상 열해석입니다\.$/.test(ko.lineSecond ?? ''),
      so);
  }

  // ---- KS: the state contact in the list of touching bodies (version 17 section 11.2): offered for a touching pair;
  // chosen, the pair's entry reads contact, Undo names it, and the list shows it after the panel is drawn again; bonded
  // and separated read as before. A version 16 file is read as version 17 (Studio's reader upgrades it by its version
  // only), so it is offered contact too; the list of a version 16 document itself is held in the node tests; in English
  // and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const box = (sketch, extrude, body, x, p) => [{op: 'sketch', id: sketch, plane: 'XY',
      points: [{id: p + 'a', xy: [x, 0]}, {id: p + 'b', xy: [x + 20, 0]}, {id: p + 'c', xy: [x + 20, 10]}, {id: p + 'd', xy: [x, 10]}],
      lines: [{id: p + '1', start: p + 'a', end: p + 'b'}, {id: p + '2', start: p + 'b', end: p + 'c'}, {id: p + '3', start: p + 'c', end: p + 'd'}, {id: p + '4', start: p + 'd', end: p + 'a'}],
      arcs: [], circles: [],
      constraints: [k(p + 'x', 'coordinate', {point: p + 'a', axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: p + 'a', axis: 'y', value: 0}),
        k(p + 'h1', 'horizontal', {line: p + '1'}), k(p + 'v1', 'vertical', {line: p + '2'}), k(p + 'h2', 'horizontal', {line: p + '3'}), k(p + 'v2', 'vertical', {line: p + '4'}),
        k(p + 'w', 'length', {line: p + '1', value: 20}), k(p + 'h', 'length', {line: p + '2', value: 10})]},
      {op: 'extrude', id: extrude, sketch, body, operation: 'new', depth: 5, flip: false}];
    const pair = version => ({format: 'openphysics-cad', version, name: 'Pair', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...box('sketch1', 'extrude2', 'body3', 0, 'a'), ...box('sketch4', 'extrude5', 'body6', 20, 'b')],
      materials: [{id: 'm', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3}],
      bodies: [{body: 'body3', material: 'm'}, {body: 'body6', material: 'm'}], interfaces: [], conditions: [], studies: []});
    const ks = {};
    for (const lang of ['en', 'ko']) {
      const r = ks[lang] = {};
      for (const version of [17, 16]) {
        const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
        tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
        tab.on('pageerror', e => errors.push(String(e)));
        await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
        await tab.setInputFiles('#session-file', {name: 'pair.json', mimeType: 'application/json',
          buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: pair(version)}))});
        await tab.waitForSelector('#cad-interfaces select', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
        const look = () => tab.evaluate(() => { const li = document.querySelector('#cad-interfaces li'), sel = li?.querySelector('select');
          return {state: li?.dataset.state ?? null, value: sel?.value ?? null, options: [...(sel?.options ?? [])].map(o => [o.value, o.textContent]),
            undo: document.getElementById('undo-edit')?.title ?? ''}; });
        const v = r[`v${version}`] = {opened: await look()};
        if (version === 17) {
          await tab.selectOption('#cad-interfaces select', 'contact').catch(() => {}); await tab.waitForTimeout(2000);
          v.contact = await look();
          if (lang === 'en') { await tab.evaluate(() => document.getElementById('cad-interfaces')?.scrollIntoView({block: 'center'})); await tab.screenshot({path: join(out, 'ks-contact-state.png')}); }
          await tab.click('#undo-edit').catch(() => {}); await tab.waitForTimeout(2000);
          v.undone = await look();
          await tab.click('#redo-edit').catch(() => {}); await tab.waitForTimeout(2000);
          v.redone = await look();
        }
        await tab.close();
      }
    }
    const words = {en: {bonded: 'bonded: heat passes', separated: 'separated: no heat passes', contact: 'contact: they press, slide and may part; heat passes', undo: 'Undo: Put body3 and body6 in contact'},
      ko: {bonded: '접합: 열이 통함', separated: '분리: 열이 통하지 않음', contact: '접촉: 누르고 미끄러지며 떨어질 수 있음, 열이 통함', undo: '실행 취소: body3·body6 접촉'}};
    check('KS the state contact offered for a touching pair (a version 16 file read as version 17); chosen, the pair reads contact with Undo naming it, back to bonded by Undo and contact again by Redo; bonded and separated as before; in English and Korean',
      ['en', 'ko'].every(lang => { const r = ks[lang] ?? {}, w = words[lang];
        return JSON.stringify(r.v17?.opened?.options) === JSON.stringify([['bonded', w.bonded], ['separated', w.separated], ['contact', w.contact]])
          && JSON.stringify(r.v16?.opened?.options) === JSON.stringify([['bonded', w.bonded], ['separated', w.separated], ['contact', w.contact]])
          && r.v17.opened.state === 'bonded' && r.v17.contact?.state === 'contact' && r.v17.contact.value === 'contact' && r.v17.contact.undo === w.undo
          && r.v17.undone?.state === 'bonded' && r.v17.redone?.state === 'contact'; }),
      ks);
  }

  // ---- KN: before a run, how each study kind treats a pair in contact (version 17 section 11.4): the steady heat run,
  // transient heat, electric and Joule conduct as through a bonded pair without a contact resistance; natural
  // frequencies treat it as separated, each side with its own support; thermo-structural is refused and says what to
  // do; structural says nothing at either order; a sweep says what the study it names does; a study
  // whose bodies leave one side out says nothing; the same model without the contact entry says nothing anywhere; in
  // English and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const box = (sketch, extrude, body, x, p) => [{op: 'sketch', id: sketch, plane: 'XY',
      points: [{id: p + 'a', xy: [x, 0]}, {id: p + 'b', xy: [x + 20, 0]}, {id: p + 'c', xy: [x + 20, 10]}, {id: p + 'd', xy: [x, 10]}],
      lines: [{id: p + '1', start: p + 'a', end: p + 'b'}, {id: p + '2', start: p + 'b', end: p + 'c'}, {id: p + '3', start: p + 'c', end: p + 'd'}, {id: p + '4', start: p + 'd', end: p + 'a'}],
      arcs: [], circles: [],
      constraints: [k(p + 'x', 'coordinate', {point: p + 'a', axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: p + 'a', axis: 'y', value: 0}),
        k(p + 'h1', 'horizontal', {line: p + '1'}), k(p + 'v1', 'vertical', {line: p + '2'}), k(p + 'h2', 'horizontal', {line: p + '3'}), k(p + 'v2', 'vertical', {line: p + '4'}),
        k(p + 'w', 'length', {line: p + '1', value: 20}), k(p + 'h', 'length', {line: p + '2', value: 10})]},
      {op: 'extrude', id: extrude, sketch, body, operation: 'new', depth: 5, flip: false}];
    const model = interfaces => ({format: 'openphysics-cad', version: 17, name: 'Pair', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...box('sketch1', 'extrude2', 'body3', 0, 'a'), ...box('sketch4', 'extrude5', 'body6', 20, 'b')],
      materials: [{id: 'm', name: 'Steel', thermal_conductivity: 50, density: 7850, specific_heat: 470, electrical_conductivity: 1e6, young_modulus: 2e11, poisson_ratio: 0.3, thermal_expansion: 1.2e-5}],
      bodies: [{body: 'body3', material: 'm'}, {body: 'body6', material: 'm'}], interfaces,
      conditions: [{id: 'bc7', kind: 'fixed_temperature', kelvin: 300, faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []}],
      studies: [{id: 'study11', name: 'Warm', kind: 'transient_heat', initial_kelvin: 293.15, time: {end_s: 60, steps: 60}},
        {id: 'study12', name: 'Volts', kind: 'electric'}, {id: 'study13', name: 'Joule', kind: 'joule'},
        {id: 'study14', name: 'Modes', kind: 'modes', count: 6, element_order: 2},
        {id: 'study15', name: 'Hot', kind: 'thermo_structural', reference_kelvin: 293.15},
        {id: 'study16', name: 'Hot one', kind: 'thermo_structural', reference_kelvin: 293.15, bodies: ['body3']},
        {id: 'study17', name: 'Press', kind: 'structural', element_order: 2},
        {id: 'study18', name: 'Length', kind: 'sweep', study: 'study17', parameter: {kind: 'dimension', sketch: 'sketch1', constraint: 'aw'}, values: [20, 30]},
        {id: 'study19', name: 'Press 1', kind: 'structural', element_order: 1}]});
    const kn = {};
    for (const lang of ['en', 'ko']) {
      const r = kn[lang] = {};
      for (const [name, doc] of [['contact', model([{bodies: ['body3', 'body6'], state: 'contact'}])], ['bonded', model([])]]) {
        const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
        tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
        tab.on('pageerror', e => errors.push(String(e)));
        await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
        await tab.setInputFiles('#session-file', {name: 'pair.json', mimeType: 'application/json',
          buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
        await tab.waitForSelector('#cad-study-list button[data-study="study11"]', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
        const notes = () => tab.evaluate(() => [...document.querySelectorAll('#cad-study-contact-notes p')].map(p => [p.dataset.note, p.className, p.textContent]));
        const m = r[name] = {heat: await tab.evaluate(() => [...document.querySelectorAll('#cad-heat-contact-note')].map(p => [p.dataset.note, p.textContent]))};
        for (const id of ['study11', 'study12', 'study13', 'study14', 'study15', 'study16', 'study17', 'study18', 'study19']) {
          await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(600);
          m[id] = await notes();
          if (lang === 'en' && name === 'contact' && id === 'study15') { await tab.evaluate(() => document.getElementById('cad-study-contact-notes')?.scrollIntoView({block: 'center'})); await tab.screenshot({path: join(out, 'kn-contact-thermo.png')}); }
        }
        await tab.close();
      }
    }
    const key = (list) => (list ?? []).map(x => x[0]);
    check('KN before a run: heat, transient heat, electric and Joule conduct through a pair in contact as bonded without its resistance; natural frequencies treat it as separated; thermo-structural refused with what to do (not when its bodies leave a side out); structural nothing at either order; a sweep as its study; nothing without the contact entry; in English and Korean',
      ['en', 'ko'].every(lang => { const c = kn[lang]?.contact ?? {}, b = kn[lang]?.bonded ?? {};
        return JSON.stringify(key(c.heat)) === '["contact_heat"]' && JSON.stringify(key(c.study11)) === '["contact_heat"]'
          && JSON.stringify(key(c.study12)) === '["contact_current"]' && JSON.stringify(key(c.study13)) === '["contact_current"]'
          && JSON.stringify(key(c.study14)) === '["contact_modes"]' && JSON.stringify(key(c.study15)) === '["contact_kind"]' && c.study15[0][1] === 'validation-warning'
          && key(c.study16).length === 0 && key(c.study17).length === 0 && key(c.study18).length === 0 && key(c.study19).length === 0
          && (lang === 'en' ? /^Heat passes across the pair in contact \(body3 · body6\) as across a bonded pair\./.test(c.heat[0][1])
            && /^Natural frequencies treat the pair in contact \(body3 · body6\) as separated/.test(c.study14[0][2])
            && /leave one of its bodies out under Bodies solved\.$/.test(c.study15[0][2])
            : /접합 쌍처럼 지나갑니다/.test(c.heat[0][1]) && /분리로 다룹니다/.test(c.study14[0][2]) && /실행이 거부됩니다/.test(c.study15[0][2]))
          && b.heat?.length === 0 && ['study11', 'study12', 'study13', 'study14', 'study15', 'study16', 'study17', 'study18', 'study19'].every(id => (b[id] ?? [1]).length === 0); }),
      kn);
  }

  // ---- KR: studies with a pair in contact through Run study (version 17 sections 11.4, 11.8 and 11.9): a
  // thermo-structural study is refused with contact_kind, naming the pair and saying what to do; at second order and at
  // first order the server solves the contact and the result lists the pair with its 50 N (body6 pushed into body3 by
  // 1 MPa over 50 mm²); in English and Korean ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const box = (sketch, extrude, body, x, p) => [{op: 'sketch', id: sketch, plane: 'XY',
      points: [{id: p + 'a', xy: [x, 0]}, {id: p + 'b', xy: [x + 20, 0]}, {id: p + 'c', xy: [x + 20, 10]}, {id: p + 'd', xy: [x, 10]}],
      lines: [{id: p + '1', start: p + 'a', end: p + 'b'}, {id: p + '2', start: p + 'b', end: p + 'c'}, {id: p + '3', start: p + 'c', end: p + 'd'}, {id: p + '4', start: p + 'd', end: p + 'a'}],
      arcs: [], circles: [],
      constraints: [k(p + 'x', 'coordinate', {point: p + 'a', axis: 'x', value: x}), k(p + 'y', 'coordinate', {point: p + 'a', axis: 'y', value: 0}),
        k(p + 'h1', 'horizontal', {line: p + '1'}), k(p + 'v1', 'vertical', {line: p + '2'}), k(p + 'h2', 'horizontal', {line: p + '3'}), k(p + 'v2', 'vertical', {line: p + '4'}),
        k(p + 'w', 'length', {line: p + '1', value: 20}), k(p + 'h', 'length', {line: p + '2', value: 10})]},
      {op: 'extrude', id: extrude, sketch, body, operation: 'new', depth: 5, flip: false}];
    const doc = {format: 'openphysics-cad', version: 17, name: 'Pair', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [...box('sketch1', 'extrude2', 'body3', 0, 'a'), ...box('sketch4', 'extrude5', 'body6', 20, 'b')],
      materials: [{id: 'm', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3, thermal_expansion: 1.2e-5}],
      bodies: [{body: 'body3', material: 'm'}, {body: 'body6', material: 'm'}], interfaces: [{bodies: ['body3', 'body6'], state: 'contact'}],
      conditions: [{id: 'bc7', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []},
        {id: 'bc8', kind: 'symmetry', faces: ['body6/extrude5/sketch4/side/b1'], unresolved: []},
        {id: 'bc10', kind: 'symmetry', faces: ['body6/extrude5/sketch4/start'], unresolved: []},
        {id: 'bc9', kind: 'pressure', pa: 1e6, faces: ['body6/extrude5/sketch4/side/b2'], unresolved: []},
        {id: 'bc11', kind: 'fixed_temperature', kelvin: 350, faces: ['body3/extrude2/sketch1/side/a4'], unresolved: []}],
      studies: [{id: 'study11', name: 'Press', kind: 'structural', element_order: 2}, {id: 'study12', name: 'Hot', kind: 'thermo_structural', reference_kelvin: 293.15, element_order: 1},
        {id: 'study13', name: 'Press 1', kind: 'structural', element_order: 1}]};
    const kr = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'pair.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
      const r = kr[lang] = {};
      for (const id of ['study12']) {
        await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(600);
        await tab.click('#cad-study-run-button').catch(() => {});
        await tab.waitForFunction(() => { const t = document.getElementById('cad-study-run-status')?.textContent ?? ''; return t !== '' && !/so far|Starting|시작하는|지금까지/.test(t); }, null, {timeout: 120000}).catch(() => {});
        await tab.waitForTimeout(500);
        r[id] = await tab.evaluate(() => document.getElementById('cad-study-run-status')?.textContent ?? '');
        if (lang === 'en') await tab.screenshot({path: join(out, 'kr-contact-refused.png')});
      }
      // second order, then first order: the contact solved, its pair in each result (the newest result open first)
      for (const [id, n] of [['study11', 1], ['study13', 2]]) {
        await tab.click(`#cad-study-list button[data-study="${id}"]`).catch(() => {}); await tab.waitForTimeout(600);
        await tab.click('#cad-study-run-button').catch(() => {});
        await tab.waitForFunction(n => new RegExp(`(Run ${n} of this model|이 모델의 결과 ${n})`).test(document.getElementById('cad-study-run-status')?.textContent ?? ''), n, {timeout: 300000}).catch(() => {});
        await tab.waitForSelector('#cad-results table.cad-contact-table', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
        r[id] = await tab.evaluate(() => ({status: document.getElementById('cad-study-run-status')?.textContent ?? '',
          cells: [...(document.querySelector('#cad-results table.cad-contact-table')?.querySelectorAll('td') ?? [])].map(x => x.textContent)}));
        if (lang === 'en' && id === 'study11') await tab.screenshot({path: join(out, 'kr-contact-solved.png')});
      }
      await tab.close();
    }
    check('KR through Run study: a thermo-structural study with a pair in contact refused with contact_kind, naming the pair; at second order and at first order the contact solved and its pair listed with 50 N, every vertex pressing, the pair closed; in English and Korean',
      ['study11', 'study13'].every(id => /Run [12] of this model/.test(kr.en?.[id]?.status ?? '') && kr.en[id].cells?.[0] === 'body3 · body6' && kr.en[id].cells[1] === '50 N'
        && /^(\d+) of \1$/.test(kr.en[id].cells[7]) && kr.en[id].cells[6] === '0 (stays closed)' && kr.ko?.[id]?.cells?.[1] === '50 N')
      && kr.en?.study13?.cells?.[0] === 'body3 · body6' && kr.en.study13.cells[1] === '50 N' && /^(\d+) of \1$/.test(kr.en.study13.cells[7]) && kr.en.study13.cells[6] === '0 (stays closed)'
      && kr.ko?.study13?.cells?.[1] === '50 N' && kr.ko.study13.cells[6] === '0 (닫힌 채)' && /^(\d+)개 중 \1개$/.test(kr.ko.study13.cells[7])
      && /A thermo-structural study cannot solve a pair in contact \(body3 · body6\) in this version: .*leave one of its bodies out under Bodies solved\./.test(kr.en?.study12 ?? '')
      && /열-구조 스터디는 접촉 쌍\(body3 · body6\)을 풀 수 없습니다/.test(kr.ko?.study12 ?? ''),
      kr);
  }

  // ---- KP: the results of a structural run with a pair in contact (version 17 section 11.8), from a real record of the
  // server's first-order contact solve (two blocks pushed together by 1 MPa over 50 mm²: 50 N): the table of the pair
  // with its pressing force, the force on the first body, the pressing and touching areas, the largest pressure and gap
  // and the vertices pressing; the note on the largest pressure; the contact pressure drawn on the faces from 0 to its
  // largest; and, on a copy of the record with a warning of section 11.9 added, the warning in words; in English and
  // Korean ----
  {
    const record = JSON.parse(await readFile(new URL('../../tests/simcase/cad17_contact_record.json', import.meta.url), 'utf8'));
    const kp = {};
    const warned = {...record, values: {...record.values, warnings: [{code: 'W-CONTACT-PRESSURE', message: 'the largest pressure is more than 12 % above the mean around its vertex'}]}};
    for (const [lang, shown] of [['en', record], ['ko', record], ['en-warned', warned]]) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang.slice(0, 2)}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'contact.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: shown.document, runs: [shown]}))});
      await tab.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      const r = kp[lang] = await tab.evaluate(async () => {
        const d = document.querySelector('#cad-results details[data-run]'); if (!d) return null; d.open = true;
        await new Promise(res => setTimeout(res, 800));
        const t = d.querySelector('table.cad-contact-table');
        const out = {caption: t?.querySelector('caption')?.textContent ?? '', head: [...(t?.querySelectorAll('th') ?? [])].map(x => x.textContent),
          cells: [...(t?.querySelectorAll('td') ?? [])].map(x => x.textContent), note: d.querySelector('.cad-contact-note')?.textContent ?? '',
          warnings: [...d.querySelectorAll('.cad-contact-warning')].map(p => [p.dataset.code, p.textContent]), maps: []};
        const sel = d.querySelector('select[id^="cad-structure-map-"]');
        out.maps = [...(sel?.options ?? [])].map(o => [o.value, o.textContent]);
        if (sel) { sel.value = 'contact_pressure'; sel.dispatchEvent(new Event('change')); await new Promise(res => setTimeout(res, 2000)); }
        out.canvas = !!document.querySelector('#canvas canvas.cad-structure-map-canvas');
        out.legend = document.querySelector('#canvas .cad-structure-legend')?.textContent ?? '';
        out.head2 = document.querySelector('#canvas .cad-result-head')?.textContent ?? '';
        out.values = document.querySelector('#canvas .cad-structure-map-values, #canvas [class*="values"]')?.textContent ?? '';
        return out;
      });
      if (lang === 'en') await tab.screenshot({path: join(out, 'kp-contact-results.png')});
      await tab.close();
    }
    const en = kp.en ?? {}, ko = kp.ko ?? {}, warnedEn = kp['en-warned'] ?? {};
    check('KP contact results from a real first-order record: the pair\'s pressing force 50 N, the force on body3 (−50, 0, 0) N, pressing and touching areas 50 mm², largest pressure 1.013 MPa, the gap at rounding read as closed, 14 of 14 vertices pressing; the note on the largest pressure; no warning, and a warning added to a copy read in words; the contact pressure map from 0; in English and Korean',
      en.caption === 'Bodies in contact' && JSON.stringify(en.cells) === JSON.stringify(['body3 · body6', '50 N', 'body3: (−50, 0, 0) N', '50 mm²', '50 mm²', '1.013 MPa', '0 (stays closed)', '14 of 14'])
      && /^The largest pressure is read at one vertex\./.test(en.note) && en.warnings?.length === 0
      && JSON.stringify(warnedEn.warnings?.map(w => w[0])) === '["W-CONTACT-PRESSURE"]' && /^The contact force is within about 5 %, but the largest contact pressure is not right at this mesh\./.test(warnedEn.warnings[0][1])
      && en.maps?.some(([v, t]) => v === 'contact_pressure' && t === 'Contact pressure') && en.canvas && en.legend === 'Blue 0 Pa — Red 1.013 MPa'
      && ko.caption === '접촉한 바디' && ko.cells?.[6] === '0 (닫힌 채)' && ko.cells?.[7] === '14개 중 14개' && /^최대 압력은 한 꼭짓점에서 읽은 값입니다\./.test(ko.note)
      && ko.maps?.some(([v, t]) => v === 'contact_pressure' && t === '접촉 압력') && ko.canvas,
      kp);
  }

  // ---- KM: the contact pressure drawn on the touching faces (version 17 section 11.8, surface.contact_faces), from a real
  // record the server wrote for the registered case CT17 (a block between two walls on a base: three pairs, the block
  // first in each): every pair's faces opaque and coloured from 0 to the record's largest
  // pressure over the model drawn see-through in grey, the note saying so; a choice of pair that draws one pair alone and
  // frames it; a pair whose first body is hidden under "Bodies shown" drawing nothing; in English and Korean ----
  {
    const record = JSON.parse(await readFile(new URL('../../tests/simcase/cad17_contact_faces_record.json', import.meta.url), 'utf8')).record;
    const km = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'contact-faces.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: record.document, runs: [record]}))});
      await tab.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      const wait = ms => tab.waitForTimeout(ms);
      const read = () => tab.evaluate(() => ({faces: document.querySelector('#canvas canvas.cad-structure-map-canvas')?.dataset.contactFaces ?? null,
        legend: document.querySelector('#canvas .cad-structure-legend')?.textContent ?? '', values: document.querySelector('#canvas .cad-structure-values')?.textContent ?? '',
        pairs: [...(document.querySelector('#canvas select[id^="cad-structure-pair-"]')?.options ?? [])].map(o => [o.value, o.textContent]),
        pair: document.querySelector('#canvas select[id^="cad-structure-pair-"]')?.value ?? null}));
      await tab.evaluate(async () => {
        const d = document.querySelector('#cad-results details[data-run]'); if (!d) return; d.open = true;
        await new Promise(res => setTimeout(res, 800));
        const sel = d.querySelector('select[id^="cad-structure-map-"]'); if (sel) { sel.value = 'contact_pressure'; sel.dispatchEvent(new Event('change')); }
      });
      await wait(2500);
      const r = km[lang] = {all: await read()};
      if (lang === 'en') await tab.screenshot({path: join(out, 'km-contact-faces-all.png')});
      await tab.selectOption('#canvas select[id^="cad-structure-pair-"]', '~body8|body12').catch(() => {}); await wait(1500);
      r.one = await read();
      if (lang === 'en') await tab.screenshot({path: join(out, 'km-contact-faces-one.png')});
      await tab.selectOption('#canvas select[id^="cad-structure-pair-"]', '').catch(() => {}); await wait(1000);
      await tab.locator('#canvas fieldset label', {hasText: 'body12'}).locator('input').uncheck().catch(() => {}); await wait(1500);
      r.hidden = await read();
      await tab.locator('#canvas fieldset label', {hasText: 'body12'}).locator('input').check().catch(() => {}); await wait(1000);
      await tab.close();
    }
    const en = km.en ?? {}, ko = km.ko ?? {};
    check('KM the contact pressure on the touching faces of a real three-pair record (CT17): 203 triangles of all pairs over a see-through shell, the bar from 0 to 14.49 MPa, the note; the pair choice (all pairs, then each by its bodies) drawing 48 triangles of body12 · body8 alone; body12 hidden drawing none; in English and Korean',
      en.all?.faces === '203' && en.all.legend === 'Blue 0 Pa — Red 14.49 MPa' && /^Colours: the contact pressure on the touching faces, drawn on the first body of each pair; the rest of the model is drawn see-through in grey\./.test(en.all.values)
      && JSON.stringify(en.all.pairs) === JSON.stringify([['', 'All pairs'], ['~body3|body12', 'body12 · body3'], ['~body8|body12', 'body12 · body8'], ['~body12|body16', 'body12 · body16']])
      && en.one?.faces === '48' && en.one.pair === '~body8|body12' && en.one.legend === 'Blue 0 Pa — Red 14.49 MPa'
      && en.hidden?.faces === '0'
      && ko.all?.faces === '203' && ko.all.legend === '파랑 0 Pa — 빨강 14.49 MPa' && /^색: 맞닿은 면의 접촉 압력\./.test(ko.all.values) && ko.all.pairs?.[0]?.[1] === '모든 쌍'
      && ko.one?.faces === '48',
      km);
  }

  // ---- KO2: a second-order contact record with curved elements (version 17 section 11.8), a real record the server wrote
  // for the registered case CT5 (a cylinder in a tube): the contact pressure on the touching faces as the ten-node faces'
  // corner triangles, coloured by the vertex pressures from 0 to the record's largest; no pair choice for one pair; in
  // English and Korean ----
  {
    const record = JSON.parse(await readFile(new URL('../../tests/simcase/cad17_contact_order2_record.json', import.meta.url), 'utf8')).record;
    const ko2 = {};
    for (const lang of ['en', 'ko']) {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name: 'contact-order2.json', mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 2, application: 'model3d', document: record.document, runs: [record]}))});
      await tab.waitForSelector('#cad-results details[data-run]', {timeout: 120000}).catch(() => {}); await tab.waitForTimeout(1500);
      ko2[lang] = await tab.evaluate(async () => {
        const d = document.querySelector('#cad-results details[data-run]'); if (!d) return null; d.open = true;
        await new Promise(res => setTimeout(res, 800));
        const t = d.querySelector('table.cad-contact-table');
        const sel = d.querySelector('select[id^="cad-structure-map-"]'); if (sel) { sel.value = 'contact_pressure'; sel.dispatchEvent(new Event('change')); }
        await new Promise(res => setTimeout(res, 2500));
        return {cells: [...(t?.querySelectorAll('td') ?? [])].map(x => x.textContent),
          faces: document.querySelector('#canvas canvas.cad-structure-map-canvas')?.dataset.contactFaces ?? null,
          legend: document.querySelector('#canvas .cad-structure-legend')?.textContent ?? '',
          pair: !!document.querySelector('#canvas select[id^="cad-structure-pair-"]')};
      });
      if (lang === 'en') await tab.screenshot({path: join(out, 'ko2-contact-order2.png')});
      await tab.close();
    }
    const en = ko2.en ?? {}, ko = ko2.ko ?? {};
    check('KO2 a second-order contact record with curved elements (CT5, a cylinder in a tube): the pair body3 · body6 in the table with its pressing force, 97 corner triangles of the touching faces drawn, the bar from 0 to 7.618 MPa, no pair choice for one pair; in English and Korean',
      en.cells?.[0] === 'body3 · body6' && en.cells?.[1] === '1192 N' && en.faces === '97' && en.legend === 'Blue 0 Pa — Red 7.618 MPa' && en.pair === false
      && ko.faces === '97' && ko.legend === '파랑 0 Pa — 빨강 7.618 MPa',
      ko2);
  }

  // ---- KF: real contact runs through Run study, on the documents of the registered cases (version 17 sections 11.6
  // and 11.9): a block on a plate held only through its contact is refused with contact_free and the motions left free
  // (CT7); pulled up, with contact_lifts naming the motion upward along +z (CT8); a force outside a T's base, with contact_lifts naming the turning about a line along +y through its point (CT15); a block beside one wall with no sideways load with contact_unfixed, one
  // way (CT17); an eccentric load on a T standing on a plate solves with part of the contact lifting (CT6: 1000 N, some
  // vertices pressing, a gap); in English and Korean ----
  {
    const cases = JSON.parse(await readFile(new URL('../../tests/simcase/cad17_contact_run_docs.json', import.meta.url), 'utf8')).runs;
    const kf = {};
    for (const lang of ['en', 'ko']) {
      const r = kf[lang] = {};
      for (const [name, c] of Object.entries(cases)) {
        const tab = await browser.newPage({viewport: {width: 1440, height: 900}});
        tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
        tab.on('pageerror', e => errors.push(String(e)));
        await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
        await tab.setInputFiles('#session-file', {name: `${name}.json`, mimeType: 'application/json',
          buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: c.document}))});
        await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).catch(() => {}); await tab.waitForTimeout(800);
        await tab.fill('#cad-mesh-form [name=mesh-size-mm]', String(c.h_mm)).catch(() => {});
        await tab.dispatchEvent('#cad-mesh-form [name=mesh-size-mm]', 'change').catch(() => {}); await tab.waitForTimeout(500);
        await tab.click(`#cad-study-list button[data-study="${c.study}"]`).catch(() => {}); await tab.waitForTimeout(600);
        await tab.click('#cad-study-run-button').catch(() => {});
        await tab.waitForFunction(() => { const t = document.getElementById('cad-study-run-status')?.textContent ?? '';
          return /can still move|pulls|움직일 수|떼어 놓습니다|refused|거부/.test(t) || !!document.querySelector('#cad-results table.cad-contact-table'); }, null, {timeout: 300000}).catch(() => {});
        await tab.waitForTimeout(1000);
        r[name] = await tab.evaluate(() => ({status: document.getElementById('cad-study-run-status')?.textContent ?? '',
          cells: [...(document.querySelector('#cad-results table.cad-contact-table')?.querySelectorAll('td') ?? [])].map(x => x.textContent)}));
        if (lang === 'en' && name === 'free') await tab.screenshot({path: join(out, 'kf-contact-free.png')});
        if (lang === 'en' && name === 'lifting') await tab.screenshot({path: join(out, 'kf-contact-lifting.png')});
        await tab.close();
      }
    }
    const en = kf.en ?? {}, ko = kf.ko ?? {}, lift = en.lifting?.cells ?? [];
    check('KF real contact runs on the registered cases\' documents: CT7 contact_free naming body7 and its motions (along x, along y, turning about z), CT8 contact_lifts pulled upward along +z, CT15 contact_lifts tipped about a line along +y through (30, 10, 20) mm, CT17 contact_unfixed one way along +x, CT6 solved with 1000 N and part of the contact lifting (fewer vertices pressing than all, a gap); each saying what to do; in English and Korean',
      /^With its supports and the contacts it touches, body7 can still move: moving along x; moving along y; turning about the z axis through \(5, 5, 10\) mm\. .*Add a support along these motions/.test(en.free?.status ?? '')
      && /^The load pulls body7 off what holds it: upward, along \+z\. A contact can only push, so nothing balances this load\. Change the load, or add a support that takes it\.$/.test(en.lifts?.status ?? '')
      && /^The load pulls body7 off what holds it: turning about a line along \+y through \(30, 10, 20\) mm\. A contact can only push/.test(en.tipping?.status ?? '')
      && /^The load is balanced, but body12 can still move one way: along \+x, away from a contact that only holds it on one side, so where it ends up is not decided\. Add a support along this motion\.$/.test(en.unfixed?.status ?? '')
      && lift[0] === 'body3 · body7' && lift[1] === '1000 N' && (m => m && Number(m[1]) < Number(m[2]))(/^(\d+) of (\d+)$/.exec(lift[7] ?? '')) && lift[6] !== '0 (stays closed)'
      && /지지 조건과 서로의 접촉만으로는 아직 움직일 수 있습니다/.test(ko.free?.status ?? '') && /받치는 곳에서 떼어 놓습니다\(위쪽, \+z 방향\)\. 접촉은 밀기만/.test(ko.lifts?.status ?? '') && /\(\(30, 10, 20\) mm를 지나는 \+y 방향 선을 축으로 회전\)/.test(ko.tipping?.status ?? '')
      && /한쪽으로 움직일 수 있어\(\+x 방향\)/.test(ko.unfixed?.status ?? '') && ko.lifting?.cells?.[1] === '1000 N',
      kf);
  }

  // ---- BK: buckling run for real (version 17 section 17): a steel column 80 × 6 × 4 mm held at x = 0 and pressed on its
  // free end by 1 MPa (24 N). Euler's cantilever, P = π² E I / (4 L²), gives 2,467 N about the 4 mm side, a load factor of
  // 102.8, and (6 / 4)² times it about the 6 mm side; the solid at the study's default size is within 1 % of both (103.4 and
  // 231, the coarse mesh a little stiff). Its estimate, its run
  // through Run study, the table and the shape drawn from the server's record, the VTU export, the Materials marks with
  // Young's modulus missing, a yield strength of 8.2 MPa typed in Materials (the stress at the first factor, about
  // 103 MPa, is above it: the warning names the body), a load 1,000 times larger (the part buckles below the loads given),
  // a load of 0 (no load: said before the run, then the server's refusal), and a sweep of the length (60 and 80 mm:
  // the factor goes as 1 / L²) ----
  {
    const k = (id, kind, f) => ({id, kind, ...f});
    const column = (pa, over = {}) => ({format: 'openphysics-cad', version: 17, name: 'Column', unit: 'mm', next_id: 100, files: [], workplanes: [],
      commands: [{op: 'sketch', id: 'sketch1', plane: 'XY',
        points: [{id: 'pa', xy: [0, 0]}, {id: 'pb', xy: [80, 0]}, {id: 'pc', xy: [80, 6]}, {id: 'pd', xy: [0, 6]}],
        lines: [{id: 'bottom', start: 'pa', end: 'pb'}, {id: 'right', start: 'pb', end: 'pc'}, {id: 'top', start: 'pc', end: 'pd'}, {id: 'left', start: 'pd', end: 'pa'}],
        arcs: [], circles: [],
        constraints: [k('cx', 'coordinate', {point: 'pa', axis: 'x', value: 0}), k('cy', 'coordinate', {point: 'pa', axis: 'y', value: 0}),
          k('h1', 'horizontal', {line: 'bottom'}), k('v1', 'vertical', {line: 'right'}), k('h2', 'horizontal', {line: 'top'}), k('v2', 'vertical', {line: 'left'}),
          k('cw', 'length', {line: 'bottom', value: 80}), k('ch', 'length', {line: 'right', value: 6})]},
        {op: 'extrude', id: 'extrude2', sketch: 'sketch1', body: 'body3', operation: 'new', depth: 4, flip: false}],
      materials: [{id: 'mat90', name: 'Steel', thermal_conductivity: 50, density: 7850, young_modulus: 2e11, poisson_ratio: 0.3}],
      bodies: [{body: 'body3', material: 'mat90'}], interfaces: [],
      conditions: [{id: 'bc91', kind: 'fixed', faces: ['body3/extrude2/sketch1/side/left'], unresolved: []},
        {id: 'bc92', kind: 'pressure', pa, faces: ['body3/extrude2/sketch1/side/right'], unresolved: []}],
      studies: [{id: 'study95', name: 'Column', kind: 'buckling', count: 3, element_order: 2},
        {id: 'study96', name: 'Length', kind: 'sweep', study: 'study95', parameter: {kind: 'dimension', sketch: 'sketch1', constraint: 'cw'}, values: [60, 80]}],
      ...over});
    const bk = {};
    const open = async (doc, name, lang = 'en') => {
      const tab = await browser.newPage({viewport: {width: 1440, height: 900}, acceptDownloads: true});
      tab.on('console', m => { if (m.type() === 'error') errors.push(m.text()); });
      tab.on('pageerror', e => errors.push(String(e)));
      await tab.goto(base + `/workspace?fresh=1&lang=${lang}`); await tab.waitForTimeout(800);
      await tab.setInputFiles('#session-file', {name, mimeType: 'application/json',
        buffer: Buffer.from(JSON.stringify({format: 'openphysics-studio-session', version: 1, application: 'model3d', document: doc}))});
      bk[name] = {opened: await tab.waitForSelector('#cad-study-run-button', {timeout: 60000}).then(() => true).catch(() => false)};
      await tab.click('#cad-study-list button[data-study="study95"]').catch(() => {}); await tab.waitForTimeout(500);
      return tab;
    };
    const count = (tab, s) => tab.evaluate(s => document.querySelectorAll(s).length, s);
    // Run study, then wait for a new result of the selector or for the run to end (the Cancel button gone)
    const runAndWait = async (tab, selector) => {
      const n = await count(tab, selector), seen = new Set();
      await tab.click('#cad-study-run-button');
      await tab.waitForSelector('#cad-study-cancel', {timeout: 10000}).catch(() => {});
      for (let i = 0; i < 1200; i++) {
        await tab.waitForTimeout(250);
        const st = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? ''); if (st) seen.add(st);
        if ((await count(tab, selector)) > n || !(await count(tab, '#cad-study-cancel'))) break;
      }
      await tab.waitForTimeout(1500);
      return [...seen];
    };
    const notesBefore = tab => tab.evaluate(() => [...document.querySelectorAll('#cad-study-buckling-notes p')].map(p => [p.dataset.note, p.textContent]));
    const table = tab => tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results .cad-buckling-results')].at(-1);
      return d ? {rows: [...d.querySelectorAll('.cad-buckling-table tr')].map(tr => [...tr.cells].map(c => c.textContent.trim())),
        notes: [...d.querySelectorAll('.cad-buckling-note')].map(p => [p.dataset.note, p.textContent]),
        canvas: !!document.querySelector('#canvas canvas.cad-buckling-map-canvas'), head: document.querySelector('#canvas .cad-result-head')?.textContent ?? '',
        // the table in the Settings panel: seen whole, without scrolling sideways
        fits: (w => !!w && w.scrollWidth <= w.clientWidth + 1)(d.querySelector('.table-scroll')), width: d.querySelector('.table-scroll')?.clientWidth ?? 0,
        exports: [...d.closest('details')?.querySelectorAll('.cad-export-go') ?? []].map(b => b.dataset.export)} : null; });
    const num = cell => Number(String(cell ?? '').replace(/,/g, '').match(/[\d.]+/)?.[0] ?? NaN);
    const download = async (tab, click) => { const [d] = await Promise.all([tab.waitForEvent('download', {timeout: 60000}), click()]);
      return {name: d.suggestedFilename(), text: (await readFile(await d.path())).toString('utf8')}; };
    // the column: estimate, run, table, shape 2, VTU, the sweep of the length
    {
      const tab = await open(column(1e6), 'column.json'), r = bk['column.json'];
      r.before = await notesBefore(tab);
      await tab.click('#cad-study-estimate').catch(() => {});
      await tab.waitForFunction(() => (document.querySelector('#cad-study-estimate-text')?.textContent ?? '') !== '', null, {timeout: 60000}).catch(() => {});
      r.estimate = await tab.evaluate(() => document.querySelector('#cad-study-estimate-text')?.textContent ?? '');
      r.progress = await runAndWait(tab, '#cad-results .cad-buckling-results');
      r.run = await table(tab);
      await tab.screenshot({path: join(out, 'bk-buckling-run.png')});
      await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-buckling-results')].at(-1)?.querySelector('.cad-buckling-table button[data-factor="2"]')?.click());
      await tab.waitForTimeout(1500);
      r.second = await tab.evaluate(() => ({head: document.querySelector('#canvas .cad-result-head')?.textContent ?? '', canvas: !!document.querySelector('#canvas canvas.cad-buckling-map-canvas')}));
      r.vtu = await download(tab, () => tab.locator('details[data-run]').last().locator('button.cad-export-go[data-export="vtu"]').click()).catch(e => ({error: String(e)}));
      r.vtu = {name: r.vtu.name, error: r.vtu.error, arrays: [...(r.vtu.text ?? '').matchAll(/Name="([^"]+)"/g)].map(m => m[1]), vtk: /^<\?xml|^<VTKFile/.test(r.vtu.text ?? '')};
      await tab.click('#cad-study-list button[data-study="study96"]').catch(() => {}); await tab.waitForTimeout(500);
      r.sweepProgress = await runAndWait(tab, '#cad-results .cad-sweep-results');
      r.sweep = await tab.evaluate(() => { const d = [...document.querySelectorAll('#cad-results .cad-sweep-results')].at(-1);
        return d ? {head: d.querySelector('.cad-sweep-head')?.textContent ?? '', cells: [...d.querySelectorAll('td')].map(x => x.textContent),
          statuses: [...d.querySelectorAll('tr[data-status]')].map(x => x.dataset.status), shown: d.querySelector('select')?.value ?? null,
          note: d.textContent.match(/[^.]*buckl[^.]*\./i)?.[0] ?? ''} : null; });
      // the shape still drawn at its size while the sweep's results came in (the canvas once fell to 1 × 1 px)
      r.afterSweep = await tab.evaluate(() => { const c = document.querySelector('#canvas canvas.cad-buckling-map-canvas'); return c ? [c.clientWidth, c.clientHeight] : null; });
      await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-sweep-results')].at(-1)?.scrollIntoView({block: 'start'}));
      await tab.screenshot({path: join(out, 'bk-buckling-sweep.png')});
      await tab.close();
    }
    // Young's modulus missing: Materials marks the field by the study's name; then a yield strength typed as 8.2 MPa
    {
      const noE = column(1e6); delete noE.materials[0].young_modulus;
      const tab = await open(noE, 'no-e.json'), r = bk['no-e.json'];
      const fields = () => tab.evaluate(() => [...document.querySelectorAll('#cad-materials input[data-property]')].map(i => [i.dataset.property, i.placeholder, i.getAttribute('aria-invalid')]));
      r.before = await notesBefore(tab); r.fields = await fields();
      await tab.evaluate(() => document.querySelector('#cad-materials input[data-property="young_modulus"]')?.scrollIntoView({block: 'center'}));
      await tab.screenshot({path: join(out, 'bk-buckling-needed.png')});
      await tab.fill('#cad-materials input[data-property="young_modulus"]', '200000000000');
      await tab.fill('#cad-materials input[data-property="yield_strength"]', '8200000');
      await tab.click('#cad-materials button[data-action="apply-material"]'); await tab.waitForTimeout(1500);
      r.after = await fields(); r.notesAfter = await notesBefore(tab);
      await tab.click('#cad-study-list button[data-study="study95"]').catch(() => {}); await tab.waitForTimeout(500);
      r.progress = await runAndWait(tab, '#cad-results .cad-buckling-results');
      r.run = await table(tab);
      await tab.evaluate(() => [...document.querySelectorAll('#cad-results .cad-buckling-note')].find(p => p.dataset.note === 'above_yield')?.scrollIntoView({block: 'center'}));
      await tab.screenshot({path: join(out, 'bk-buckling-yield.png')});
      await tab.close();
    }
    // a load 1,000 times larger: the first factor is below 1, and the warning says the part buckles under the loads given
    {
      const tab = await open(column(1e9), 'below.json'), r = bk['below.json'];
      r.progress = await runAndWait(tab, '#cad-results .cad-buckling-results');
      r.run = await table(tab);
      await tab.screenshot({path: join(out, 'bk-buckling-below.png')});
      await tab.close();
    }
    // a load of 0, in Korean: no load, said before the run; Run study is refused by the server in the same words' sense
    {
      const tab = await open(column(0), 'zero.json', 'ko'), r = bk['zero.json'];
      r.before = await notesBefore(tab);
      r.progress = await runAndWait(tab, '#cad-results .cad-buckling-results');
      r.added = await count(tab, '#cad-results .cad-buckling-results');
      r.messages = await tab.evaluate(() => document.querySelector('#mp-messages')?.textContent ?? '');
      r.status = await tab.evaluate(() => document.querySelector('#cad-study-run-status')?.textContent ?? '');
      await tab.evaluate(() => document.querySelector('#cad-study-buckling-notes p[data-note="no_load"]')?.scrollIntoView({block: 'center'}));
      await tab.screenshot({path: join(out, 'bk-buckling-no-load-ko.png')});
      await tab.close();
    }
    const c = bk['column.json'] ?? {}, y = bk['no-e.json'] ?? {}, b = bk['below.json'] ?? {}, z = bk['zero.json'] ?? {};
    const euler = 9.8696044 * 2e11 * (6 * 4 ** 3 / 12 * 1e-12) / (4 * 0.08 ** 2) / 24;
    // the table says three digits; the sweep's cells say six, and its 80 mm point is the column's run
    const f1 = num(c.run?.rows?.[1]?.[1]), f2 = num(c.run?.rows?.[2]?.[1]), s60 = num(c.sweep?.cells?.[2]), s80 = num(c.sweep?.cells?.[8]);
    bk.expected = {f1: euler, f2: euler * 2.25};
    check('BK buckling run for real: estimate, Run study, three factors from the record with the first within 2 % of Euler\'s cantilever (102.8) and the second about (6 / 4)² times it; the table seen whole in the Settings panel, one note of what a factor is and none of straight edges (the column has no curved face); the shape drawn and shape 2 chosen, still drawn at its size after the sweep; the VTU holds every shape; Materials marks Young\'s modulus as needed by the study; a yield strength of 8.2 MPa typed in Materials warns that the column yields before it buckles; a load 1,000 times larger warns that it buckles below the loads; a load of 0 is said before the run and refused, in Korean; a sweep of the length gives its first factor as 1 / L²',
      c.opened && c.estimate !== '' && !!c.run && c.run.rows.length === 4 && Math.abs(f1 / euler - 1) < 0.02 && Math.abs(f2 / f1 / 2.25 - 1) < 0.05
      && c.run.fits && c.run.width >= 280 && c.run.notes.filter(([key]) => key === 'factor').length === 1
      && !c.run.notes.some(([key]) => key === 'straight') && !!y.run && y.run.fits
      && c.run.canvas && /Buckling shape 1 · 103×/.test(c.run.head) && c.afterSweep?.[0] > 300 && c.afterSweep[1] > 200 && c.second?.canvas && c.second.head !== c.run.head
      && !c.vtu?.error && c.vtu.vtk && ['buckling_1', 'buckling_2', 'buckling_3'].every(a => c.vtu.arrays.includes(a))
      && !!c.sweep && c.sweep.statuses.length === 2 && c.sweep.statuses.every(s => s === 'done') && c.sweep.shown === 'factor_1'
      && Math.abs(s80 / euler - 1) < 0.02 && Math.abs(s60 / s80 / (80 / 60) ** 2 - 1) < 0.01 && Math.abs(s80 / f1 - 1) < 0.005
      && y.opened && y.fields?.some(([p, t, inv]) => p === 'young_modulus' && /needed by/.test(t) && inv === 'true') && y.before?.some(([key]) => key === 'properties')
      && !y.after?.some(([p, , inv]) => p === 'young_modulus' && inv === 'true') && !y.notesAfter?.some(([key]) => key === 'properties')
      && !!y.run && y.run.notes.some(([key, t]) => key === 'above_yield' && /body3/.test(t) && /8\.2 MPa/.test(t))
      && !!b.run && num(b.run.rows?.[1]?.[1]) < 1 && b.run.notes.some(([key, t]) => key === 'below_load' && /0\.103/.test(t))
      && z.opened && z.before?.some(([key, t]) => key === 'no_load' && /0이 아닌 압력이나 힘도/.test(t)) && z.added === 0 && /하중이 걸리지 않습니다/.test(z.status),
      bk);
  }

  // ---- L: Korean from data-cad-ko ----
  await page.evaluate(() => document.querySelector('#v5-check')?.remove());
  await page.selectOption('select:has(option[value="ko"])', 'ko').catch(() => {});
  const korean = await page.evaluate(async () => {
    const K = await import('/workspace-assets/workspace-cad-ko.mjs');
    const p = document.createElement('p'); p.id = 'ko-check';
    K.cadText(p, K.cadRefusal({code: 'CAD_FEATURE_IN_USE', params: {dependents: ['wp4']}, path: '/commands/1'},
      {commands: [{op: 'sketch', id: 'sketch1'}, {op: 'extrude', id: 'extrude2'}]}));
    document.querySelector('#mp-messages').append(p);
    await new Promise(r => setTimeout(r, 100));
    return {lang: document.documentElement.lang, text: p.textContent};
  });
  check('L Korean refusal from code and params', korean.lang === 'ko' && korean.text.startsWith('형상 extrude2을(를) wp4'), korean);
  check('no console errors', errors.length === 0, {errors});
} finally {
  report.failed = fail;
  await writeFile(join(out, 'report.json'), JSON.stringify(report, null, 2) + '\n');
  await browser.close();
}
process.exit(fail.length ? 1 : 0);
