// Read a file the browser downloads into a folder, only once the browser has finished writing it.
// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
//
// A download can be listed in its folder before the browser has written all of it: on macOS a
// session file was read the moment its name appeared and failed with "Unexpected end of JSON input"
// (2026-12-03). readSettled polls the file every 100 ms and returns it only when (i) its size is
// non-zero and its size and modification time are the same at two consecutive polls, and (ii) its
// content is complete for its kind: JSON.parse succeeds (kind 'json') or the PNG signature is at the
// start and an IEND chunk at the end (kind 'png'). Until the deadline it keeps polling; then it throws,
// naming the path, the last size and the last reason. It never returns a partial file.
// Node built-ins only; the path is used as given (callers build it with path.join).
import {readFile, stat} from 'node:fs/promises';

export const POLL_MS = 100;
const PNG_SIGNATURE = Buffer.from([0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a]);
const PNG_IEND = Buffer.from([0x00, 0x00, 0x00, 0x00, 0x49, 0x45, 0x4e, 0x44, 0xae, 0x42, 0x60, 0x82]);
const sleep = ms => new Promise(resolve => setTimeout(resolve, ms));

// null when the bytes are complete for their kind, else the reason they are not
export function incomplete(bytes, kind) {
  if (kind === 'json') {
    try { JSON.parse(bytes.toString('utf8')); return null; } catch (error) { return String(error.message); }
  }
  if (kind === 'png') {
    if (bytes.length < PNG_SIGNATURE.length + PNG_IEND.length || !bytes.subarray(0, 8).equals(PNG_SIGNATURE)) return 'no PNG signature';
    return bytes.subarray(bytes.length - PNG_IEND.length).equals(PNG_IEND) ? null : 'no IEND chunk at the end';
  }
  throw new Error('readSettled: unknown kind ' + kind);
}

// The file's bytes (kind 'png') or text (kind 'json') once it is settled and complete; deadline is a
// Date.now() value.
export async function readSettled(path, {kind, deadline}) {
  incomplete(Buffer.alloc(0), kind);   // an unknown kind throws before any wait
  let previous = null, size = null, reason = 'not found';
  for (;;) {
    let now = null;
    try { now = await stat(path); } catch (error) { reason = String(error.code ?? error.message); }
    if (now) {
      size = now.size;
      if (now.size === 0) reason = 'empty';
      else if (previous && previous.size === now.size && previous.mtimeMs === now.mtimeMs) {
        const bytes = await readFile(path);
        // the bytes read must be the size seen twice, and complete
        if (bytes.length === now.size) {
          reason = incomplete(bytes, kind);
          if (reason === null) return kind === 'json' ? bytes.toString('utf8') : bytes;
        } else reason = `read ${bytes.length} bytes of ${now.size}`;
      } else reason = 'still changing';
    }
    previous = now;
    if (Date.now() >= deadline) throw new Error(`download not complete by the deadline: ${path} (last size ${size ?? 'none'}; ${reason})`);
    await sleep(POLL_MS);
  }
}
