// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The browser checks name the checkout they serve: servedOrigin asks the interpreter, in isolated mode, where it
// imports simcase from, and the git revision of that checkout; an interpreter without simcase is refused.
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');const os=require('node:os');const path=require('node:path');
const root=path.resolve(__dirname,'../..');
let S;
test.before(async()=>{S=await import(path.join(root,'tools/studio_browser/served_origin.mjs'));});

test('a fake interpreter that imports simcase from a git checkout is named with its revision', ()=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'served-'));
 const file=path.join(dir,'pkg','simcase','__init__.py');fs.mkdirSync(path.dirname(file),{recursive:true});fs.writeFileSync(file,'');
 const git=(...a)=>require('node:child_process').execFileSync('git',['-C',dir,...a],{encoding:'utf8'});
 git('init','-q');git('-c','user.email=t@example.invalid','-c','user.name=t','commit','-q','--allow-empty','-m','x');
 const python=path.join(dir,'python');
 fs.writeFileSync(python,`#!/bin/sh\n[ "$1" = "-I" ] || exit 3\necho ${file}\n`);fs.chmodSync(python,0o755);
 const o=S.servedOrigin(python);
 assert.equal(o.simcase,file);assert.equal(o.revision,git('rev-parse','HEAD').trim());assert.equal(o.changed,false);
 assert.equal(S.servedOriginLine(python),`[served] ${python}: simcase from ${file} (git ${o.revision})`);
});

test('an interpreter that cannot import simcase is refused, not passed over', ()=>{
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'served-'));
 const python=path.join(dir,'python');
 fs.writeFileSync(python,'#!/bin/sh\necho "ModuleNotFoundError: No module named simcase" >&2\nexit 1\n');fs.chmodSync(python,0o755);
 assert.throws(()=>S.servedOrigin(python),/cannot import simcase: ModuleNotFoundError/);
});
