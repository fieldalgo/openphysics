// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The colour bar's title and unit for a surface or a cut of a run record: each kind names its own quantities from the
// record (its result format and, where the menu depends on it, its document). A field no kind's list names, and any
// field of a record whose kind has no list here, is shown with a visible "no unit known", never as a temperature in K.
import {colourBarTitle} from './workspace-model3d.mjs';
import {QUANTITIES as JOULE_QUANTITIES} from './workspace-model3d-fields.mjs';
import {RUN_RECORD,TRANSIENT_RECORD,JOULE_RECORD,STRESS_RECORD,ELASTIC_RECORD,MODES_RECORD,MOVING_RECORD} from './workspace-model3d-session.mjs';
import {recordKind} from './workspace-model3d-cells.mjs';
import {QUANTITIES as STRESS_QUANTITIES} from './workspace-model3d-stress.mjs';
import {QUANTITIES as STRUCTURE_QUANTITIES} from './workspace-model3d-structure.mjs';
import {QUANTITIES as MODES_QUANTITIES} from './workspace-model3d-modes.mjs';
import {isNonlinearRecord,quantitiesOf as nlQuantitiesOf,unitWords as nlUnitWords} from './workspace-model3d-nonlinear.mjs';
import {isWaveRecord,quantitiesOf as waveQuantitiesOf} from './workspace-model3d-wave.mjs';
import {isExplicitRecord,quantitiesOf as exQuantitiesOf} from './workspace-model3d-explicit.mjs';
import {isPrestressedRecord,quantitiesOf as prestressedQuantitiesOf,quantityOf as prestressedQuantityOf} from './workspace-model3d-prestressed.mjs';

export const NO_UNIT='(no unit known)';
export const UNKNOWN_TITLE='Surface values';
/** A heat record: its surface without a field is the temperature (the steady and transient heat runs, and a draft). */
export const isHeatRecord=rec=>!rec?.result||rec.result===RUN_RECORD||rec.result===TRANSIENT_RECORD;
const TEMPERATURE=Object.freeze({field:'temperature',label:'Temperature',unit:'K',title:colourBarTitle});
const FIXED=Object.freeze({[JOULE_RECORD]:JOULE_QUANTITIES,[STRESS_RECORD]:STRESS_QUANTITIES,[ELASTIC_RECORD]:STRUCTURE_QUANTITIES,[MODES_RECORD]:MODES_QUANTITIES});
/** The quantities a record's kind colours by ([] for a kind with none here). */
export function quantitiesFor(rec){
 if(isHeatRecord(rec))return [TEMPERATURE];
 if(isWaveRecord(rec))return waveQuantitiesOf(rec);
 if(isNonlinearRecord(rec))return nlQuantitiesOf(rec);
 if(isExplicitRecord(rec))return exQuantitiesOf(rec);
 if(isPrestressedRecord(rec))return ['mode','static'].flatMap(view=>prestressedQuantitiesOf(view));
 return FIXED[recordKind(rec?.result)]??[];                            // on hexahedra as on tetrahedra
}
/**
 * The quantity a record's surface field is, or null when its kind names none. A surface without a field is the
 * temperature only for a kind that has one (heat, Joule heating, thermoelasticity, induction heating, conjugate heat).
 */
export function legendQuantity(rec,field){
 const q=quantitiesFor(rec).find(q=>q.field===(field||'temperature'))??null;
 return q&&isPrestressedRecord(rec)?prestressedQuantityOf(q.field,undefined,rec):q;   // its title says when the static state has buckled
}
/** The colour bar's {title, unit, quantity} (a dimensionless quantity is named so). */
export function legendOf(rec,field){
 const q=legendQuantity(rec,field);
 if(!q)return {title:field?`${UNKNOWN_TITLE} (${field})`:UNKNOWN_TITLE,unit:NO_UNIT,quantity:null};
 // a moving conductor's Peclet number: each end of the bar reads "0.2 (dimensionless)", not "0.2 1"
 if(rec?.result===MOVING_RECORD&&q.unit==='1')return {title:q.title,unit:nlUnitWords(q).slice(2),quantity:q};
 return {title:q.title,unit:isNonlinearRecord(rec)||!q.unit?nlUnitWords({unit:q.unit||'1'}):q.unit,quantity:q};
}
/** A cut answer with the unit of its range: the server's, else its field's, else "no unit known" (never K by default). */
export function withCutUnit(cut,rec){
 if(!cut?.temperature_min||cut.temperature_min.unit)return cut;
 const unit=legendOf(rec,cut.field).unit;
 return {...cut,temperature_min:{...cut.temperature_min,unit},temperature_max:cut.temperature_max&&{...cut.temperature_max,unit}};
}
