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

/** A stand-in interpreter that imports simcase from `file`; it answers only with (or only without) -I. */
function interpreter(file,isolated=true){
 const dir=fs.mkdtempSync(path.join(os.tmpdir(),'served-')),python=path.join(dir,'python');
 fs.mkdirSync(path.dirname(file),{recursive:true});if(!fs.existsSync(file))fs.writeFileSync(file,'');
 fs.writeFileSync(python,`#!/bin/sh\n[ "$1" ${isolated?'=':'!='} "-I" ] || exit 3\necho ${file}\n`);fs.chmodSync(python,0o755);return python;
}
const temporary=()=>fs.mkdtempSync(path.join(os.tmpdir(),'served-'));
const printed=run=>{const log=console.log,lines=[];console.log=(...a)=>lines.push(a.join(' '));try{run();}finally{console.log=log;}return lines;};

test('the simcase of another checkout stops the check, after it is named', ()=>{
 const other=path.join(temporary(),'packages','simcase','src','simcase','__init__.py'),python=interpreter(other);let lines=[];
 assert.throws(()=>{const log=console.log;console.log=t=>lines.push(t);try{S.requireOrigin(python);}finally{console.log=log;}},
  error=>error.message.includes(other)&&/not this working tree's .*--simcase installed/.test(error.message));
 assert.equal(lines.length,1);assert.ok(lines[0].startsWith(`[served] ${python}: simcase from ${other} (`),lines[0]);
});

test('the working tree\'s own simcase passes, also through a link', ()=>{
 const own=path.join(root,'packages','simcase','src','simcase','__init__.py');
 assert.equal(printed(()=>S.requireOrigin(interpreter(own))).length,1);
 const dir=temporary(),tree=path.join(dir,'real','__init__.py'),link=path.join(dir,'link');fs.mkdirSync(path.dirname(tree));fs.writeFileSync(tree,'');fs.symlinkSync(path.dirname(tree),link);
 printed(()=>S.requireOrigin(interpreter(path.join(link,'__init__.py')),'tree',{tree}));
});

test('an installed simcase is checked only when it is asked for, and then a source folder is refused', ()=>{
 const wheel=path.join(temporary(),'lib','python3.12','site-packages','simcase','__init__.py'),python=interpreter(wheel);
 assert.throws(()=>printed(()=>S.requireOrigin(python)),/--simcase installed/);
 assert.equal(printed(()=>S.requireOrigin(python,'installed')).length,1);
 assert.throws(()=>printed(()=>S.requireOrigin(interpreter(path.join(temporary(),'src','simcase','__init__.py')),'installed')),/a source folder and not an installed simcase/);
 assert.throws(()=>S.requireOrigin(python,'wheel'),/tree or installed, not wheel/);
});

test('every browser check that starts Studio itself says which simcase it means', ()=>{
 const dir=path.join(root,'tools/studio_browser'),own=fs.readdirSync(dir).filter(f=>f.endsWith('_browser.mjs')&&/'-m', ?'(simcase\.studio|uvicorn)'/.test(fs.readFileSync(path.join(dir,f),'utf8')));
 assert.ok(own.length>=6,own.join());
 for(const f of own){const text=fs.readFileSync(path.join(dir,f),'utf8');assert.ok(text.includes('requireOrigin(')||text.includes('expected-installed-root'),f);}
 // the wheels' own check asks for the installed one, for all of its scripts
 const install=fs.readFileSync(path.join(root,'tools/check_platform_install.py'),'utf8');assert.equal(install.split('"--simcase", "installed"').length-1,2);
});
