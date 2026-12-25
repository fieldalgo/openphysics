// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Undo and Redo of a model edit say what they did (the third customer walk: after Undo the status line still read the
// edit's own "Delete defeature4: done.").
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const src=fs.readFileSync(path.join(__dirname,'../../packages/simcase/src/simcase/studio/static/workspace-model3d-view.mjs'),'utf8');

test('Undo and Redo name the edit they undid or redid, in English and Korean',()=>{
 assert.ok(src.includes("function historyNotice(said,[en,ko]){if(typeof said?.en==='string'&&typeof ctx.notice==='function')ctx.notice(document.documentElement.lang==='ko'?`${said.ko??said.en}: ${ko}`:`${en}: ${said.en}.`);}"));
 assert.ok(/function undoEdit\(\)\{if\(!history\?\.canUndo\)return;const said=history\.undoLabel;[^\n]*historyNotice\(said,\['Undone','취소했습니다\.'\]\)/.test(src));
 assert.ok(/function redoEdit\(\)\{if\(!history\?\.canRedo\)return;const said=history\.redoLabel;[^\n]*historyNotice\(said,\['Redone','다시 적용했습니다\.'\]\)/.test(src));
});
