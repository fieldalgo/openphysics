// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
import {korean, showPageWords} from './workspace-cad-ko.mjs';
import {model3dKorean} from './workspace-model3d-ko.mjs';

/** A text's Korean: the CAD table's, else the 3D physics modules' own Korean (review), else the text. */
export function koreanOf(english) {
  const cad = korean(english);
  return cad !== english ? cad : (model3dKorean(english) ?? english);
}

const attributes = ['aria-label', 'aria-description', 'title', 'placeholder'];
const choiceKey = 'openphysics-studio-cad-language';
const supported = value => value === 'ko' || value === 'en';
const excluded = '[translate=no], script, style, textarea, kbd, svg, option:not([value]), code:not([data-face-label])';

export function installCadLanguage(select) {
  const requested = new URL(location.href).searchParams.get('lang');
  let saved;
  try { saved = localStorage.getItem(choiceKey); } catch { /* Storage is optional. */ }
  let language = (supported(requested) ? requested : saved) === 'ko' ? 'ko' : 'en';
  let enabled = false;
  let translating = false;
  const originals = new WeakMap();

  function update(node, name) {
    const text = name ? node.getAttribute(name) : node.data;
    if (!text) return;
    const record = originals.get(node);
    const prior = record?.get(name);
    const english = prior?.translated === text ? prior.english : text;
    // CAD refusals and diagnostics carry their Korean, written from the code and params (cadText).
    const given = name ? null : node.parentElement?.getAttribute('data-cad-ko');
    const translated = translating ? (given ?? koreanOf(english)) : english;
    if (translated === text) return;
    if (translating) {
      const fields = record ?? new Map();
      fields.set(name, {english, translated});
      originals.set(node, fields);
    } else {
      record?.delete(name);
    }
    if (name) node.setAttribute(name, translated);
    else node.data = translated;
  }

  function visit(node) {
    if (node.nodeType === Node.TEXT_NODE) {
      if (!node.parentElement?.closest(excluded)) update(node, null);
      return;
    }
    if (node.nodeType !== Node.ELEMENT_NODE || node.closest(excluded)) return;
    for (const name of attributes) if (node.hasAttribute(name)) update(node, name);
    for (const child of node.childNodes) visit(child);
  }

  // The solver and the file/recovery handlers render asynchronously. Only visit newly
  // rendered nodes or changed labels. Never rebuild a control, its focus or the WebGL canvas.
  const observer = new MutationObserver(records => {
    for (const record of records) {
      if (!record.target.isConnected) continue;
      if (record.type === 'childList') {
        for (const node of record.addedNodes) visit(node);
      } else if (record.type === 'characterData' || record.attributeName === 'data-cad-ko') {
        visit(record.target);
      } else if (!record.target.closest(excluded)) {
        update(record.target, record.attributeName);
      }
    }
  });

  // page: the page shown, whose own sentences are read (addWords)
  let shownPage = null;
  function show(active, page = null) {
    enabled = active;
    showPageWords(shownPage = page);
    select.hidden = !active;
    const useKorean = active && language === 'ko';
    if (useKorean === translating) return;
    translating = useKorean;
    observer.disconnect();
    document.documentElement.lang = useKorean ? 'ko' : 'en';
    visit(document.body);
    if (useKorean) observer.observe(document.body, {
      childList: true, characterData: true, subtree: true,
      attributes: true, attributeFilter: [...attributes, 'data-cad-ko'],
    });
  }

  select.value = language;
  select.addEventListener('change', () => {
    language = select.value === 'ko' ? 'ko' : 'en';   // only the two literals reach links and the URL
    const url = new URL(location.href);
    url.searchParams.set('lang', language);
    history.replaceState(history.state, '', url);
    try { localStorage.setItem(choiceKey, language); } catch { /* The URL still remembers. */ }
    show(enabled, shownPage);
  });
  return {show, cardUrl: url => supported(requested) || language === 'ko' ? url + (language === 'ko' ? '&lang=ko' : '&lang=en') : url};
}
