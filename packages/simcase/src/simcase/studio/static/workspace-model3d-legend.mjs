// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The colour bar's title and unit for a surface of a run record: each kind names its own quantity from the record
// (its result format and, where the menu depends on it, its document).
import {colourBarTitle} from './workspace-model3d.mjs';
import {quantityOf} from './workspace-model3d-fields.mjs';
import {STRESS_RECORD,ELASTIC_RECORD,MODES_RECORD} from './workspace-model3d-session.mjs';
import {quantityOf as stressQuantityOf} from './workspace-model3d-stress.mjs';
import {quantityOf as modesQuantityOf} from './workspace-model3d-modes.mjs';
import {isNonlinearRecord,quantityOf as nlQuantityOf,unitWords as nlUnitWords} from './workspace-model3d-nonlinear.mjs';
import {isWaveRecord,quantityOf as waveQuantityOf} from './workspace-model3d-wave.mjs';
import {isExplicitRecord,quantitiesOf as exQuantitiesOf} from './workspace-model3d-explicit.mjs';

/** The quantity a record's surface field is, or null (no field: the surface temperature). */
export function legendQuantity(rec,field){
 if(!field)return null;
 if(isWaveRecord(rec))return waveQuantityOf(rec,field);
 if(isNonlinearRecord(rec))return nlQuantityOf(rec,field);
 if(isExplicitRecord(rec))return exQuantitiesOf(rec).find(x=>x.field===field)??null;
 if(rec?.result===STRESS_RECORD||rec?.result===ELASTIC_RECORD)return stressQuantityOf(field);
 if(rec?.result===MODES_RECORD)return modesQuantityOf(field);
 return quantityOf(field);
}
/** The colour bar's {title, unit} (N1: a dimensionless quantity is named so). */
export function legendOf(rec,field){
 const q=legendQuantity(rec,field);
 return q?{title:q.title,unit:isNonlinearRecord(rec)?nlUnitWords(q):q.unit,quantity:q}:{title:colourBarTitle,unit:'K',quantity:null};
}
