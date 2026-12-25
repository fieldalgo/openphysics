// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The steady heat run's element order (cad_document_v16.md section 28): a setting of the run, beside h_mm, never a key of
// the document; 1 by default. Its words say what second order does and does not do (section 28.6), and no more.
/** Version 16 section 28.1: the run settings with element_order 2, or as they are at order 1 (absent means 1). */
export const withHeatOrder=(settings,order)=>order===2?{...settings,element_order:2}:settings;
/**
 * Version 16 section 28.6: what the steady heat's element order does and does not do, {en, ko}, or null. At order 2:
 * nearer where air surrounds a part, little on a part alone, and temperatures below the ambient can remain on a coarse
 * convection face. At order 1 with an air region (`air`): order 2 is recommended there. At order 1 without one: null.
 * Never that order 2 removes temperatures below the ambient.
 */
export function heatOrderText(order,air){
 if(order===2)return {en:'Second order brings a part\'s temperature much nearer where air or another poor conductor surrounds it; on a part alone it changes little. It does not keep every temperature within its bounds: on a coarse convection face some may still fall below the ambient, and a finer mesh on those faces is the remedy. It takes several times the time of first order.',
  ko:'2차는 공기나 다른 열이 잘 통하지 않는 물질이 부품을 둘러쌀 때 부품의 온도를 훨씬 가깝게 맞춥니다. 부품만 있을 때는 거의 바뀌지 않습니다. 모든 온도를 범위 안에 두지는 않습니다: 성긴 대류 면에서는 주변 온도보다 낮은 값이 남을 수 있으며, 그 면에 더 촘촘한 메시를 주는 것이 해결책입니다. 1차보다 몇 배 오래 걸립니다.'};
 if(air)return {en:'This model has air around a part: second order brings the part\'s temperature much nearer there.',
  ko:'이 모델에는 부품을 둘러싼 공기가 있습니다: 2차가 그 부품의 온도를 훨씬 가깝게 맞춥니다.'};
 return null;
}
