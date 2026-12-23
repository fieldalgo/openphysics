// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Particles and rays: what the page (workspace-tracing-view.mjs) shows, as pure functions of a run record
// (studio-tracing3d-run-v1, tracing_runs.py) and its words in both languages. Nothing here draws or asks the server.
// The tables count every path of the run; the drawing holds the paths the record kept. A particle's path is stored at
// the output times only, so it is drawn straight between them and never placed at a time that was not stored. A ray's
// path holds every point where it turned.

export const CHARGED='em.charged_particles3d',DRAG='flow.particles3d',RAYS='em.rays3d';
export const TYPES=Object.freeze([CHARGED,DRAG,RAYS]);
export const RECORD='studio-tracing3d-run-v1';
export const EXAMPLES_URL='/static/tracing-examples.json';
export const COLOURINGS=Object.freeze(['status','release','speed']);
/** The nearest path is picked within this many CSS pixels. */
export const PICK_PX=10;

const STRINGS=Object.freeze({
 en:Object.freeze({app:'Particles and rays',view_note:'Paths are drawn from the run; the document is opened as it is and never edited here.',
  charged:'Charged particles',drag:'Spheres in a flow',rays_kind:'Light rays',
  open_example:'Open example',open_file:'Open document',run:'Run',running:'Running…',cancel:'Cancel',
  cancelled:'Run cancelled; no result was kept.',wait:'Wait for the run of Particles and rays to finish, or cancel it.',silent:'The Studio server has not answered. You can open another model; the run may be lost.',document:'Document',run_node:'Run',checked:'read, ready to run',refused:'refused',
  not_run:'not run yet',summary:'Document in words',source:'Document text (read only)',messages:'Messages',no_messages:'No messages.',
  colour_by:'Colour by',status:'How it ended',release:'Release',speed:'Speed',time:'Time',play:'Play',pause:'Pause',
  highlight:'Show arrivals at',all:'all boundaries',fit:'Fit',iso:'Isometric',
  straight:'Between output times a path is drawn straight; the run does not store what lies between.',
  turns:'Every point where a ray turned is drawn.',
  drawn_all:'Paths drawn: {total}, all of them.',drawn_some:'{count} of {total} paths are drawn; the tables count all {total}.',
  arrivals:'Arrivals',boundary:'Boundary',wall:'Wall',stopped:'Stopped',escaped:'Escaped',arrival_time:'Arrival time',
  arrival_speed:'Arrival speed',optical_path_length:'Optical path length',range_head:'{name}: least, mean, greatest',
  statuses:'How the paths ended',paths_in:'{total} paths in {seconds} s',none:'—',not_arrived:'{count} of {total} reached no wall.',
  pick:'Click a path or its end to read it.',picked:'Point {number} of release {release}: {status}{where}.',
  where:' at {boundary}',ended_at:'Ended at {value}',end_speed:'speed {value}',optical:'optical path length {value}',
  now_moving:'at {time} still moving',position:'position {x}, {y}, {z}',
  no_run:'Run the document to see its paths.',run_done:'Run {n} complete: {total} paths in {seconds} s.',opened:'Opened {file}',
  canvas:'Paths of {total} {what} at {time}',canvas_rays:'Paths of {total} rays',particles:'particles',rays:'rays',
  help:'Arrow keys turn the view, Shift with them moves it, + and − zoom, F fits it.',
  warning:'Warning',information:'Information',legend_moving:'still moving at this time',legend_between:'faces between regions',
  view_failed:'The 3D view could not start ({why}); the tables are unchanged.',still_running:'Still running after {minutes} minutes. Cancel ends it.',drawn_at:'{boundary}: {count} of {total} arrivals are drawn.',
  s_completed:'still inside at the last time',s_stopped:'stopped at a wall',s_escaped:'left through a boundary',
  s_reflection_limit:'ended: too many reflections in one step',s_speed_limit:'ended: a tenth of the speed of light',
  s_path_limit:'ended: longest path reached',s_interaction_limit:'ended: met 1,000 surfaces',s_lost:'lost in the mesh',
  a_escape:'escape',a_stop:'stop',a_reflect:'reflect',
  older_record:'This record is not one of the Particles and rays page.',other_kind:'Particles and rays opens {types} documents; this one is {kind}.'}),
 ko:Object.freeze({app:'입자와 광선',view_note:'경로는 실행 결과를 그린 것입니다. 문서는 그대로 열며 여기서 고치지 않습니다.',
  charged:'전하 입자',drag:'유동 속의 구',rays_kind:'광선',
  open_example:'예제 열기',open_file:'문서 열기',run:'실행',running:'실행 중…',cancel:'취소',
  cancelled:'실행을 취소했습니다. 남긴 결과가 없습니다.',wait:'입자와 광선의 실행이 끝날 때까지 기다리거나 취소하세요.',silent:'Studio 서버가 답하지 않았습니다. 다른 모델을 열 수 있으며, 그 실행은 잃을 수 있습니다.',document:'문서',run_node:'실행',checked:'읽음, 실행할 수 있음',refused:'거부됨',
  not_run:'아직 실행하지 않음',summary:'문서를 풀어 쓴 글',source:'문서 원문(읽기 전용)',messages:'알림',no_messages:'알림이 없습니다.',
  colour_by:'색',status:'끝난 방식',release:'무리',speed:'속력',time:'시각',play:'재생',pause:'멈춤',
  highlight:'도착한 곳으로 가려 보기',all:'모든 경계',fit:'맞춤',iso:'등각',
  straight:'출력 시각 사이는 직선으로 잇습니다. 그 사이의 경로는 저장하지 않습니다.',
  turns:'광선이 꺾인 점을 모두 그립니다.',
  drawn_all:'전체 {total}개를 모두 그림.',drawn_some:'전체 {total}개 중 {count}개를 그림. 표는 {total}개를 모두 셉니다.',
  arrivals:'도착',boundary:'경계',wall:'벽',stopped:'멈춤',escaped:'나감',arrival_time:'도착 시각',
  arrival_speed:'도착 속력',optical_path_length:'광로 길이',range_head:'{name}: 최소, 평균, 최대',
  statuses:'경로가 끝난 방식',paths_in:'경로 {total}개, {seconds}초',none:'—',not_arrived:'전체 {total}개 중 {count}개는 벽에 닿지 않았습니다.',
  pick:'경로나 끝점을 누르면 값을 읽습니다.',picked:'무리 {release}의 {number}번: {status}{where}.',
  where:' · {boundary}',ended_at:'끝난 시각 {value}',end_speed:'속력 {value}',optical:'광로 길이 {value}',
  now_moving:'{time}에 아직 움직임',position:'위치 {x}, {y}, {z}',
  no_run:'문서를 실행하면 경로가 보입니다.',run_done:'실행 {n} 완료: 경로 {total}개, {seconds}초.',opened:'{file} 문서를 열었습니다',
  canvas:'{time}의 {what} {total}개 경로',canvas_rays:'광선 {total}개 경로',particles:'입자',rays:'광선',
  help:'화살표는 돌리기, Shift와 화살표는 옮기기, +와 −는 확대와 축소, F는 맞춤입니다.',
  warning:'경고',information:'안내',legend_moving:'이 시각에 아직 움직임',legend_between:'영역 사이의 면',
  view_failed:'3D 보기를 시작하지 못했습니다({why}). 표는 그대로입니다.',still_running:'{minutes}분이 지났고 아직 실행 중입니다. 취소를 누르면 끝냅니다.',drawn_at:'{boundary}: 도착 {total}개 중 {count}개를 그림.',
  s_completed:'마지막 시각에 아직 안에 있음',s_stopped:'벽에서 멈춤',s_escaped:'경계로 나감',
  s_reflection_limit:'끝남: 한 단계에 너무 많이 튐',s_speed_limit:'끝남: 빛의 속력의 10분의 1',
  s_path_limit:'끝남: 가장 긴 경로에 이름',s_interaction_limit:'끝남: 면을 1,000번 만남',s_lost:'메시에서 놓침',
  a_escape:'나감',a_stop:'멈춤',a_reflect:'튐',
  older_record:'입자와 광선 화면의 기록이 아닙니다.',other_kind:'입자와 광선 화면은 {types} 문서를 엽니다. 이 문서는 {kind}입니다.'}),
});
let LANGUAGE='en';
export const LANGUAGES=Object.freeze(Object.keys(STRINGS));
export const setLanguage=l=>{if(!(l in STRINGS))throw new Error(`No words for language ${JSON.stringify(l)}.`);LANGUAGE=l;};
export const language=()=>LANGUAGE;
export const wordKeys=l=>Object.keys(STRINGS[l]);
export const words=(key,vars={})=>String(STRINGS[LANGUAGE][key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));

const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const fail=message=>{throw new Error(message);};
/** The document's one physics entry: {name, type}; refused in words for another type. */
export function entryOf(doc){
 const entries=isObject(doc?.physics)?Object.entries(doc.physics):[],type=entries.length===1?entries[0][1]?.type:undefined;
 if(!TYPES.includes(type))fail(words('other_kind',{types:TYPES.join(', '),kind:entries.length?entries.map(([,e])=>e?.type).join(', '):'—'}));
 return {name:entries[0][0],type};
}
export const kindWords=type=>words({[CHARGED]:'charged',[DRAG]:'drag',[RAYS]:'rays_kind'}[type]);
export const statusWords=status=>words('s_'+status);

function decode(text,Type){
 const bytes=typeof Buffer!=='undefined'?Uint8Array.from(Buffer.from(text,'base64')):Uint8Array.from(atob(text),c=>c.charCodeAt(0));
 return new Type(bytes.buffer);
}

/** The drawing model of a record: every array decoded, positions as stored (m). For particles the point of path i at
 * output time k is row k*count + i; for rays the points of path i are the rows offsets[i] to offsets[i + 1]. */
export function modelOf(record){
 if(record?.result!==RECORD||!TYPES.includes(record.kind)||!isObject(record.paths)||!isObject(record.surface))fail(words('older_record'));
 const p=record.paths,rays=record.what==='rays',nodes=decode(record.surface.nodes,Float32Array);
 const lo=[Infinity,Infinity,Infinity],hi=[-Infinity,-Infinity,-Infinity];
 for(let i=0;i<nodes.length;i++){const c=i%3;if(nodes[i]<lo[c])lo[c]=nodes[i];if(nodes[i]>hi[c])hi[c]=nodes[i];}
 return {rays,total:record.total,count:p.count,time:record.time,times:rays?1:record.time.length,
  id:decode(p.id,Uint32Array),release:decode(p.release,Uint32Array),status:decode(p.status,Uint32Array),boundary:decode(p.boundary,Int32Array),
  value:decode(p.value,Float64Array),endSpeed:rays?null:decode(p.end_speed,Float64Array),
  position:decode(p.position,Float32Array),offsets:rays?decode(p.offsets,Uint32Array):null,
  speed:rays?null:decode(p.speed,Uint16Array),speedScale:rays?null:p.speed_scale,
  statuses:record.statuses,releases:record.release_names,boundaries:record.boundary_names,
  nodes,triangles:decode(record.surface.triangles,Uint32Array),groups:record.surface.groups,
  centre:lo.map((l,c)=>(l+hi[c])/2),halfExtent:lo.map((l,c)=>(hi[c]-l)/2)};
}

/** Whether path i has ended at output time k. A particle that was followed to the last time has not. */
export const endedAt=(m,i,k)=>m.rays||(m.statuses[m.status[i]]!=='completed'&&m.value[i]<=m.time[k]);
/** The row in `position` where path i is at output time k (a ray: its end). */
export const rowAt=(m,i,k)=>m.rays?m.offsets[i+1]-1:k*m.count+i;

/** The path segments as pairs of rows, in the order of time, and how many indices are drawn at each output time:
 * drawing indices[0 : upTo[k]] shows the paths up to time k. A segment after a particle's end is left out. */
export function segments(m){
 const out=[],upTo=[];
 if(m.rays){
  for(let i=0;i<m.count;i++)for(let r=m.offsets[i];r+1<m.offsets[i+1];r++)out.push(r,r+1);
  return {indices:Uint32Array.from(out),upTo:[out.length]};
 }
 upTo.push(0);
 for(let k=1;k<m.times;k++){
  for(let i=0;i<m.count;i++)if(!endedAt(m,i,k-1))out.push((k-1)*m.count+i,k*m.count+i);
  upTo.push(out.length);
 }
 return {indices:Uint32Array.from(out),upTo};
}

/** The marker shape of path i at time k: 'moving', 'stopped', 'escaped' or 'ended' (at a limit of the trace). */
export function shapeAt(m,i,k){
 const status=m.statuses[m.status[i]];
 if(!endedAt(m,i,k))return 'moving';
 return status==='stopped'||status==='escaped'?status:'ended';
}
export const SHAPES=Object.freeze(['moving','stopped','escaped','ended']);
/** {shape: rows of the markers at time k}. */
export function markers(m,k){
 const out=Object.fromEntries(SHAPES.map(s=>[s,[]]));
 for(let i=0;i<m.count;i++)out[shapeAt(m,i,k)].push(rowAt(m,i,k));
 return out;
}

const PALETTE=[[44,111,156],[200,80,40],[47,133,90],[122,72,160],[176,128,20],[190,50,110],[20,140,140],[110,110,110]];
const STATUS_COLOUR={completed:[44,111,156],stopped:[47,133,90],escaped:[176,112,20],ended:[196,40,50]};
const DIM=[214,220,228];
/** blue, cyan, green, yellow, red: the colour of a share of the largest speed. */
export function speedColour(t){
 const stops=[[48,84,191],[33,168,214],[77,186,92],[245,204,51],[214,61,46]],x=Math.min(1,Math.max(0,t))*(stops.length-1),i=Math.min(stops.length-2,Math.floor(x)),u=x-i;
 return stops[i].map((a,c)=>Math.round(a+(stops[i+1][c]-a)*u));
}
export const releaseColour=r=>PALETTE[r%PALETTE.length];
export const statusColour=s=>STATUS_COLOUR[s]??STATUS_COLOUR.ended;
/** The colourings a record offers: rays have no speed. */
export const colouringsOf=m=>COLOURINGS.filter(c=>c!=='speed'||!m.rays);
/** RGB bytes per row of `position`. `boundary`: an index into boundary_names; other paths are drawn grey. */
export function colours(m,by,boundary=null){
 const out=new Uint8Array(m.position.length);
 const paint=(row,c)=>{out[3*row]=c[0];out[3*row+1]=c[1];out[3*row+2]=c[2];};
 for(let i=0;i<m.count;i++){
  const dim=boundary!==null&&m.boundary[i]!==boundary;
  const c=dim?DIM:by==='release'?releaseColour(m.release[i]):statusColour(m.statuses[m.status[i]]);
  if(m.rays)for(let r=m.offsets[i];r<m.offsets[i+1];r++)paint(r,c);
  else for(let k=0;k<m.times;k++){const row=k*m.count+i;paint(row,!dim&&by==='speed'?speedColour(m.speed[row]/65535):c);}
 }
 return out;
}

/** The canvas point (CSS pixels) of a point given from the centre of the model, for a camera frame of frameOf. */
export function project(frame,p){
 const d=[p[0]-frame.position[0],p[1]-frame.position[1],p[2]-frame.position[2]],along=a=>d[0]*a[0]+d[1]*a[1]+d[2]*a[2];
 return [(along(frame.x)/frame.halfWidth+1)/2*frame.width,(1-along(frame.y)/frame.halfHeight)/2*frame.height];
}
const pointOf=(m,row)=>[0,1,2].map(c=>m.position[3*row+c]-m.centre[c]);
/** The path nearest a canvas point at time k, within PICK_PX; its marker is preferred over a line at equal distance. */
export function nearest(m,frame,k,px,py){
 let best=null,least=PICK_PX;
 const at=row=>project(frame,pointOf(m,row));
 for(let i=0;i<m.count;i++){
  const end=at(rowAt(m,i,k)),d=Math.hypot(end[0]-px,end[1]-py);
  if(d<least||(d===least&&best===null)){least=d;best=i;}
 }
 if(best!==null)return best;
 least=PICK_PX;
 for(let i=0;i<m.count;i++){
  const first=m.rays?m.offsets[i]:0,last=m.rays?m.offsets[i+1]-1:k;let a=null;
  for(let r=first;r<=last;r++){
   const b=at(m.rays?r:r*m.count+i);
   if(a){
    const vx=b[0]-a[0],vy=b[1]-a[1],l=vx*vx+vy*vy,t=l>0?Math.min(1,Math.max(0,((px-a[0])*vx+(py-a[1])*vy)/l)):0;
    const d=Math.hypot(a[0]+t*vx-px,a[1]+t*vy-py);if(d<least){least=d;best=i;}
   }
   a=b;
  }
 }
 return best;
}

const PREFIX=[[1,''],[1e-3,'m'],[1e-6,'µ'],[1e-9,'n'],[1e-12,'p'],[1e-15,'f']];
/** A value with four significant digits and a prefix that keeps it between 1 and 1000: "3.372 ns", "5.931e+6 m/s". */
export function quantity(value,unit){
 if(value===null||value===undefined||!Number.isFinite(value))return words('none');
 const size=Math.abs(value);
 if(unit!=='m/s'&&size>0&&size<1){const [s,p]=PREFIX.find(([x])=>size>=x*0.99995)??PREFIX.at(-1);return `${Number((value/s).toPrecision(4))} ${p}${unit}`;}
 return `${size>=1e5||(size>0&&size<1e-3)?value.toExponential(3):Number(value.toPrecision(4))} ${unit}`;
}
export const timeText=(m,k)=>quantity(m.time[k],'s');

/** The arrival table: one row per boundary of the run, every path counted. A boundary nobody reached has "—". */
export function arrivalTable(record){
 const keys=record.what==='rays'?['optical_path_length']:['arrival_time','arrival_speed'];
 const range=r=>r===null?words('none'):['minimum','mean','maximum'].map(k=>quantity(r[k].value,r[k].unit)).join(', ');
 return {head:[words('boundary'),words('wall'),words('stopped'),words('escaped'),...keys.map(k=>words('range_head',{name:words(k)}))],
  rows:record.boundary_names.map(name=>{const r=record.arrivals[name];
   return {name,cells:[name,words('a_'+r.wall_action),String(r.stopped),String(r.escaped),...keys.map(k=>range(r[k]))]};})};
}
export const statusRows=record=>record.statuses.map(s=>[statusWords(s),String(record.count_by_status[s])]);
export const notArrivedText=record=>words('not_arrived',{count:record.count_not_arrived,total:record.total});
/** "2000 of 10000 paths are drawn; …", or that all are. */
export const drawnText=record=>words(record.paths.count<record.total?'drawn_some':'drawn_all',{count:record.paths.count,total:record.total});
/** Of the arrivals at one boundary (an index into boundary_names), how many are drawn. */
export function drawnAtText(record,m,boundary){
 const name=record.boundary_names[boundary],r=record.arrivals[name];
 return words('drawn_at',{boundary:name,count:m.boundary.reduce((n,b)=>n+(b===boundary),0),total:r.stopped+r.escaped});
}
export const pathNote=record=>words(record.what==='rays'?'turns':'straight');

/** The words of path i at time k: its release and number, how and where it ended, and its values. */
export function describe(m,i,k){
 // the number of a path within its release counts from 0, as the diagnostics of a run do; it needs every path, so it
 // comes from the ids of the drawn paths and the releases' sizes given by numberIn
 const boundary=m.boundary[i],lines=[words('picked',{number:numberIn(m,i),release:m.releases[m.release[i]],status:statusWords(m.statuses[m.status[i]]),
  where:boundary>=0?words('where',{boundary:m.boundaries[boundary]}):''})];
 if(m.rays)lines.push(words('optical',{value:quantity(m.value[i],'m')}));
 else{
  if(!endedAt(m,i,k))lines.push(words('now_moving',{time:timeText(m,k)}));
  lines.push(words('ended_at',{value:quantity(m.value[i],'s')}),words('end_speed',{value:quantity(m.endSpeed[i],'m/s')}));
 }
 const row=rowAt(m,i,k),[x,y,z]=[0,1,2].map(c=>quantity(m.position[3*row+c],'m'));
 lines.push(words('position',{x,y,z}));
 return lines;
}
/** The number of path i within its release, from 0. `m.first` holds the first path of each release (firstOfReleases). */
const numberIn=(m,i)=>m.id[i]-(m.first?.[m.release[i]]??0);
/** The number, over all paths, of the first path of each release, from the document (releases are laid out in order). */
export function firstOfReleases(doc){
 const {name}=entryOf(doc),out=[];let next=0;
 for(const r of Object.values(doc.physics[name].releases)){out.push(next);next+=r.grid?r.grid.counts[0]*r.grid.counts[1]:r.position.length;}
 return out;
}
