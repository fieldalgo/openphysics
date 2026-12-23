// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The session files of the pages of their own (Transient magnetics, Plates and shells, 2D physics, 3D frames) as
// File › Open reads them: by their application, with the page's own reader, before the version rules of the optical
// and multiphysics sessions (whose versions 1 to 5 predate the units and naming batch; a page's versions count
// from 1 on their own).
import {readMagnetics2dSession} from './workspace-magnetics2d-session.mjs';
import {readShellSession} from './workspace-shell-session.mjs';
import {readPhysics2dSession} from './workspace-physics2d-session.mjs';
import {readFrameSession} from './workspace-frame-session.mjs';

/** application → {card: the Model library card of its page, read: the page's session reader}. The applications are
 * written out (each session module's *_APPLICATION, which the tests compare) and the readers called when a file is
 * read: this module is imported by workspace-notebook.mjs, which the session modules import in turn. */
export const PAGE_SESSIONS=Object.freeze({
 magnetics2d:Object.freeze({card:'transient-magnetics',read:doc=>readMagnetics2dSession(doc)}),
 'plates-shells':Object.freeze({card:'plates-shells',read:doc=>readShellSession(doc)}),
 physics2d:Object.freeze({card:'physics2d',read:doc=>readPhysics2dSession(doc)}),
 frames:Object.freeze({card:'frames',read:doc=>readFrameSession(doc)}),
});

/** A page's session read by its page's reader ({application, version, document, runs, ...}), or null when `doc` is not
 * one (another session, or not a session); the reader's refusal is thrown in its own words. */
export function pageSession(doc){
 if(doc===null||typeof doc!=='object'||Array.isArray(doc)||doc.format!=='openphysics-studio-session')return null;
 const page=typeof doc.application==='string'&&Object.hasOwn(PAGE_SESSIONS,doc.application)?PAGE_SESSIONS[doc.application]:null;
 return page?page.read(doc):null;
}
