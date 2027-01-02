// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's page in the workspace (slice B of the Studio 3D view; docs/packages/simcase/
// workspace.md, "3D models"): its tree, its property tables, the 3D view with picking, the faces
// list and Use for → New selection, and its Messages. Every edit sends the whole document to
// /api/model3d/check; the tree's coverage words and every refusal come from the server's exact
// complex, and the check also answers the mesh estimate or the refusal that blocks meshing. Mesh 1
// runs slice C's job (/api/model3d/mesh, /api/model3d/jobs/…) and shows its mesh view; the mesh is
// view state, kept neither in Undo nor in files. One Undo history holds the documents.
// Heat transfer (3D) edits the document's thermal.steady3d block; Run solves it with the run routes
// (/api/model3d/run, /api/model3d/runs/…), and each finished run is kept as its record (up to 10, saved
// with the model); Results show a run's surface temperature, a cut plane, a probe and its values.
import {keepTyped,restoreTyped,rowsTyped,setAside,markRows} from './workspace-pending-edits.mjs';
import {VALUE_FORM,typedNames,typedWords,focusTyped} from './workspace-model3d-typed.mjs';
import {drawPanel,focusAfterAnswer} from './workspace-keep-field.mjs';
import {acceptanceKeeper,REASON_DROPPED} from './workspace-accepted.mjs';
import {ask,SILENT} from './workspace-patience.mjs';
import {warningsHtml,warningLines,chosenLanguage} from './workspace-warnings.mjs';
import {evidenceHtml} from './workspace-evidence.mjs';
import {isCadDocument,cadSessionFile} from './workspace-cad-document.mjs';
import {OPEN_LABEL,checkCadAt} from './workspace-cad-history.mjs';
import {createCadPanel} from './workspace-cad-panel.mjs';
import * as cadFeatures from './workspace-cad-features.mjs';
import * as cadPhysics from './workspace-cad-physics.mjs';
import * as cadAssembly from './workspace-cad-assembly.mjs';
import {cadContacts} from './workspace-cad-contacts.mjs';
import {treeOperations,runCadEdit} from './workspace-cad-tree.mjs';
import {BLANK3D} from './workspace-sketch-solid.mjs';
import {mountSketch,newSketch} from './workspace-sketch-plane.mjs';
import {bindFacePull} from './workspace-sketch-drag.mjs';
import {View3D} from '/model3d-assets/model3d-view.mjs';
import {MeshView3D} from '/model3d-assets/model3d-mesh-view.mjs';
import {CANCELLED,longer,meshBlocked,progressText,statsRows,stepList} from '/model3d-assets/model3d-mesh-model.mjs';
import {decode,faceLines,regionColor} from '/model3d-assets/model3d-model.mjs';
import {treeOpen,groupHeading,itemAttributes,treeState,bindTree,treeFocus,restoreTreeFocus} from './workspace-tree.mjs';
import {markPageTabs} from './workspace-tabs.mjs';
import {bindExtrude,choiceInput,vertexActions} from './workspace-model3d-extrude.mjs';
import {CARD3D,CARDS3D,MODEL3D_NOTE,MODEL3D_CAPABILITY,card3dOf,meshRefusalText,meshSizeOffers,meshTimeText,studioEstimateText,meshingLabel,MESH_REFUSED_STATUS,FEATURE_TYPES,Model3dHistory,addFeature,addLayer,addParameter,blockReason,componentName,deleteFeature,deleteParameter,deletedText,
 duplicateFeature,editField,featureLabel,fieldNote,conductorNote,fieldsOf,getField,meshReason,meshRefusal,moveFeature,refusalMessage,removeLayer,removedLayerText,setParameter,shownUnit,treeRows,
 heatOf,setFixedTemperature,removeFixedTemperature,setHeatSource,removeHeatSource,setConductivity,editableRegions,runReason,keptRunFor,noNeedText,
 model3dSequenceHeading,solvedPhysics,valuesRows,runProgress,boundaryNameFor,styledBoundaryName,answeredRoute,editRoute,takesSelections,NO_SELECTIONS,facesInTwo,fixedPageWithoutRoute,rememberedRoute,routeBasis,selectionOwner,deleteSelectionProblem,deleteSelection,deletedSelectionText,followedNode,selectionRefusal,staleEdit,SELECTION_NOT_MADE,fixedFeatures,fixedOwnerProblem,fixedReadOnlyText,addFaceToFixed,removeFaceFromFixed,setFixedFeatureValue,removeFixedFeature,addFaceToSelection,removeFromSelection,selectionLock,listedNames,nodeBoundary,boundaryFaces,resolvedFaces,writtenFacesProblem,faceRouteProblem,sideText,extrudeTagOf,temperatureColor,expectedHeatRate,keptRunText,HEAT_RATE_SIGN,surfaceSpanText,SURFACE_END,cutSpanText,CUT_STEPS_SUMMARY,CUT_STEPS_HELP,deltaColor,heatSourceRegions,cutLegend,cutUnit,cutFileName,runCutName,SECTION_CUT_NAME,plural,refusalLead,FOR_SUPPORT,layerMiddles,layerSelectHtml,sectionAnswer,hasLayers,estimateChangeText,estimateChange,meshSettings,meshRelation,lengthFieldHtml,regionsKeyAction,regionsPressAction,otherMeshText,rateMeshText,studyConditionsText,regionToggles,namesPanel,OWN_NAMES_HEAD,SHARED_NAMES_HEAD,NO_OWN_NAME,shownText,runCompleteText,meshDoneText,keptMeshLabel,nameScopes,interiorHint,useTemperatureProblem,fixedNoticeText,crossingAdvice,adviceText,adviceOffers,cutColor,RUN_GONE,runGoneText,afterRunAnswer} from './workspace-model3d.mjs';
import {writeModel3dSession,documentDigest,meshIsCurrent,runIsCurrent,MAX_RUNS} from './workspace-model3d-session.mjs';
import {TemperatureView3D} from './workspace-model3d-results.mjs';
import {runLengthUnit,NO_MAP_TEXT} from './workspace-model3d-recovery.mjs';
import {NEEDS_TWO,SAME_INPUTS,compareRows,keyNotes,heatRateNote,defaultPair,pairProblem,jouleCompareRows,stressCompareRows,deltaLegend,deltaRange,deltaEnds,encodeF32,inputChanges,surfaceComparison} from './workspace-model3d-compare.mjs';
// a moving conductor's body through feature edits
import {movingEdit} from './workspace-model3d-switches.mjs';
// T1 (H3): the time-dependent study's settings and a time-dependent run's results
import {isTransient,studyRow,switchStudy,setTimesRange,setTimesList,setInitialTemperature,setHeatCapacity,setSourceWindow,sourceWindow,timesOf,showTime,unevenTimesText} from './workspace-model3d-transient.mjs';
import {isTransientRecord,recordTimes,sliderState,frameSurface,valuesRowsAt,tmaxSeries,heatRateSeries,lineGraph,probeSeriesText,BALANCE_NOTE,transientCompleteText,RANGES} from './workspace-model3d-time.mjs';
// J1 (H3): Electric currents and a steady Joule run's quantities
import {isJoule,JOULE_RECORD,addElectricCurrents,removeElectricCurrents,setPotential,addGround,removePotential,setElectricalConductivity,terminalLabels} from './workspace-model3d-joule.mjs';
import {quantitiesOf,NO_JOULE_MAP,quantityOf,fieldSurface,fieldCut,jouleRows as jouleValueRows,probeText as jouleProbeText} from './workspace-model3d-fields.mjs';
import {canonicalJson} from './workspace-model3d-session.mjs';
// S1 (H3): Solid mechanics and a thermal stress run's fields, deformed surface and values
import {isStress,STRESS_RECORD,addSolidMechanics,removeSolidMechanics,setSupport,removeSupport,setStressFree,setYoungsModulus,setPoissonRatio,setExpansionCoefficient,
 supportLabels,rollerAxis,STRESS_FREE_DEFAULT,CORNER_NOTE,QUANTITIES as STRESS_QUANTITIES,quantityOf as stressQuantityOf,needsServer,recomputeText as stressRecomputeText,
 deformation,stressSurface,stressCut,stressValueRows,probeText as stressProbeText} from './workspace-model3d-stress.mjs';
// E1, M1: Structure and Natural frequencies (no heat; physics.solid) and their runs
import {ELASTIC,ELASTIC_RECORD,solidOf,addStructure,removeSolid,setSolidSupport,removeSolidSupport,setTraction,setGaugePressure,setBodyForce,removeLoad,
 loadLabels,QUANTITIES as STRUCTURE_QUANTITIES,structureSurface,structureCut,structureValueRows,structureProbeText,structureCompareRows,
 heldComponents,STRINGS as SOLID_STRINGS} from './workspace-model3d-structure.mjs';
import {MODES_RECORD,addModes,setModeCount,setMassDensity,QUANTITIES as MODES_QUANTITIES,quantityOf as modesQuantityOf,modesSurface,modesCut,
 modeText,frequencyRows,modesValueRows,frequenciesCsv,modeShapeCsv,modesProbeText,modesCompareRows,modeCountOf,MAXIMUM_MODES} from './workspace-model3d-modes.mjs';
import {recordKind,cellCount,cellRows,meshText,elementsHtml,setElementChoice,refusesHexahedra,STRINGS as ELEMENT_WORDS,meanStressRows,stressNote} from './workspace-model3d-cells.mjs';
// natural frequencies under a static load
import {isPrestressedRecord,prestressedOf,addPrestressed,removePrestressed,setPrestressedField,useSameSupports,prestressedPage,prestressedRunPage,prestressedSurface,
 prestressedCut,prestressedProbeText,prestressedCompareRows,prestressedListText,prestressedCompleteText,prestressedFrequenciesCsv,prestressedShapeCsv,noticeLines as prestressedNotices,
 quantitiesOf as prestressedQuantitiesOf,rowOf as prestressedRowOf,STRINGS as PRESTRESSED_STRINGS} from './workspace-model3d-prestressed.mjs';
const SW=SOLID_STRINGS.en,PW=()=>PRESTRESSED_STRINGS[chosenLanguage()];
// N1: Contact, Plasticity and Large deformation (no heat; physics.solid) and their runs, which answer one load step
import {nonlinearOf,plasticModelOf,addContact,addPlasticity,addLargeDeformation,removeNonlinear,setSupport as setNlSupport,removeSupport as removeNlSupport,
 setPrescribedDisplacement,removePrescribedDisplacement,setContactPair,removeContactPair,setLoadFactors,setLoadSteps,setPlasticProperty,
 isNonlinearRecord,isSteppedRecord,quantitiesOf as nlQuantitiesOf,quantityOf as nlQuantityOf,unitWords as nlUnitWords,stepsOf,lastStep,fieldAtStep,inRecord,
 recomputeText as nlRecomputeText,nonlinearSurface,nonlinearCut,nonlinearValueRows,stepRows,stepHeader,nonlinearProbeText,nonlinearCompareRows,
 kindName as nlKindName,runWords as nlRunWords,CONTACT,PLASTIC,HYPER,STRINGS as NL_STRINGS,
 setFriction,setModel,setC01Fraction,setOgdenTerms,modelWords,isFrictional,MODEL_TYPES,stepFactor,
 FINITE,FINITE_RECORD,HYPER_RECORD,addFinitePlasticity,setFiniteOrder,setMeanDilatation,setCurvedFaces,setLockingAccept,hasCavity,
 curveColumns,defaultCurve,curveSvg,stoppedOf,stoppedText,compareStopped,lastOnlyFields,runStatus} from './workspace-model3d-nonlinear.mjs';   // F1; large-strain plasticity
import {waveOf,addWave,removeWave,isWaveRecord,STRINGS as WAVE_STRINGS,DRIVEN,INDUCTION,PRESSURE,AMODES,DRIVEN_RECORD,kindName as waveKindName,
 MAGNETOSTATICS,EDDY,PIEZO_MODES,PIEZO_HARMONIC,addConductor,setConductorValue,removeConductor,setRemanence,setBhModel,setSupport as setPiezoSupport,   // M2
 setGroundElectrodes,setTerminalElectrode,setFloatingElectrodes,setElectrodePotential,isComplexKind,isComplexRecord,
 TOPOLOGY,CONJUGATE,MOVING,waveRows,setNarrowDuct,removeNarrowDuct,setTraction as setTopologyTraction,setBodyForce as setTopologyBodyForce,setTopologyValue,   // R12
 setFrequency as setWaveFrequency,setPorts,setAbsorbing,setMatchedLayer,matchedLayerText,setElementOrder,setPermittivity,setMaterialValue,addCoil,setCoilValue,removeCoil,setFluxWalls,
 setCondition,setConvection,removeCondition,setWaveModeCount,quantitiesOf as waveQuantitiesOf,quantityOf as waveQuantityOf,menuOf,menuWord,waveSurface,
 waveCut,waveValueRows,scatteringRows,usedMaterials,waveProbeText,waveCompareRows,waveCompleteText,quantityNote,runWords as waveRunWords,   // W1
 STOKES3D,NAVIER_STOKES3D,isFlowKind,setFlowVelocity,setFlowType} from './workspace-model3d-wave.mjs';   // 3D flow
// X1: explicit dynamics (no heat; physics.solid) and its runs, which answer one output time at a time
import {legendOf,withCutUnit} from './workspace-model3d-legend.mjs';
import {EXPLICIT,explicitOf,isExplicitRecord,addExplicit,removeExplicit,explicitForm,deleteExplicit,setExplicitValue,setExplicitTimes,
 costText as explicitCostText,outputTimes,shownOutput,keptStep,keptText,timeLabel as explicitTimeLabel,quantitiesOf as exQuantitiesOf,
 fromRecord as exFromRecord,explicitSurface,scaleText as exScaleText,explicitValueRows,historyGraphs,warningRows as exWarningRows,stoppedBanner,stopNotice as exStopNotice,
 driveText,contactText,vectorText as explicitVectorText,explicitCompareRows,probeText as exProbeText,viscosityText,STRINGS as EX_STRINGS,MAX_POISSON} from './workspace-model3d-explicit.mjs';
const XW=EX_STRINGS.en;
import {MOISTURE,HYGROTHERMAL,isMoistureKind,isMoistureRecord,moistureWhat,moistureNote,moistureTimeTable,vonMisesNote,lastEntry,STRINGS as MOISTURE_STRINGS} from './workspace-model3d-moisture.mjs';
import {recordFields,axesSection,setRecordValue,setOrthotropic,setAxes,setTurn,removeAxes,shownValue,CONDUCTIVITY_KINDS,STRINGS as DIRECTION_STRINGS} from './workspace-model3d-directions.mjs';
import {moisturePage,moistureOf,setMoistureField,setHumidity,setMoistureSupport,setTemperatures,setImpermeable,setStoredRange,setStoredList,changedPhysics} from './workspace-model3d-moisture-edit.mjs';
import {thermoOf,isThermoRecord,isThermoTimed,thermoTimes,thermoRows,setThermoValue,thermoSettings,thermoSurface,thermoCut,thermoProbeText,thermoRunPage,
 completeText as thermoCompleteText,colourWords,holdsTime,say as sayBoth,thermoLine,put} from './workspace-model3d-thermoelectric.mjs';   // thermoelectric devices
import {rotatingRunWords,rotatingProbeTextKo,isRotating,isRotatingRecord,rotatingOf,settingFields as rotatingFields,setValue as setRotatingValue,setStaticForm,setAxisymmetric,setSupport as setRotatingSupport,removeSupport as removeRotatingSupport,
 openState as rotatingOpenState,attention as rotatingAttention,rotatingSections,rotatingStudy,shapesHere,shapeWords,shapeCsv,hasShapes,restSurface,STRINGS as ROTATING_STRINGS,KEPT as ROTATING_KEPT,heldRows} from './workspace-model3d-rotating.mjs';
import {studyPlanHtml,sequenceText} from './workspace-model3d-study.mjs';
import {componentsOf,listedTimes} from './workspace-number.mjs';
import {unchangedForm} from './workspace-form.mjs';
import {finishedState,stateText,stateHtml,attentionHtml} from './workspace-run-state.mjs';
const VW=WAVE_STRINGS.en,OW=MOISTURE_STRINGS.en,DW=DIRECTION_STRINGS.en;
const NW=NL_STRINGS.en;
const isSolidRecord=r=>isPrestressedRecord(r)||recordKind(r?.result)===ELASTIC_RECORD||recordKind(r?.result)===MODES_RECORD||isNonlinearRecord(r)||isWaveRecord(r)||isExplicitRecord(r);   // X1   // W1: answered by their own modules too

import {isCellKind,isCellRecord,cellPage,cellNote,cellTables,keepHtml,KEPT} from './workspace-model3d-cell.mjs';
import {keptHtml,bindKept} from './workspace-model3d-material.mjs';
const WORDS={estimateText:studioEstimateText,meshBlocked};      // the words passed to the pure helpers (Y2: Studio 3D's estimate words)
const esc=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'})[c]);

/**
 * ctx: {$, ui, notice(text), render(), request(url, body) → reply JSON (POST), get(url) → reply JSON, applications(host),
 * onHistory(), projectLine()}. Returns the model's interface for workspace-app.mjs.
 */
/** What the page says of a server that has stopped answering. */
const SILENT_TEXT='The Studio server has not answered. You can open another model; what is going there may be lost.';
export function createModel3dView(ctx){
 const {$}=ctx;
 let doc=null,title=CARD3D.title,history=null,shown=false,inProject=false;
 let card=null;                 // the Library card the model came from (its id), or null
 let check=null,refused=null,lastGood=null,lastDomain=null,routeMemo=null,request=0,checking=false,answers=0;      // answers: checks answered for the then-current model
 let meshCurrent=false,resultCurrent=false;      // whether the mesh and the shown run are of the current geometry
 let selection='geometry',face=null,hidden=new Set();
 const drafts=new Map();          // field key → {raw, problem}
 const treeView=treeState();
 let viewer=null,canvas3d=null,sketch=null,pullMode=false,cancelPull=null;
 // version 13: the assembly operations (workspace-cad-assembly.mjs)
 const cadPanel=createCadPanel({ops:treeOperations(cadFeatures),physics:cadPhysics,assembly:cadAssembly}),cadDrafts=new Map();
 let contactsHistory=null;        // stage 7c: the history whose contact flags cadContacts holds
 let cadResult=null,cadMessage='',cadCode=null,cadRefused=null;      // cadRefused: {code, params, path, doc} of the last refusal (doc: the refused edit's document)
 // A CAD edit (edit: its label, or null for the label read from the change) is recorded only after its
 // replay succeeds, as one history entry; a check replays the current document. Either answer is
 // tagged with the document revision it was asked at: an answer for another revision, or one
 // overtaken by a newer request (a draft, Undo, Redo, another edit), changes nothing.
 async function checkCad(candidate,edit=false,label=null,{contacts=null}={}){
  const id=++request,h=history,current=()=>request===id&&history===h;
  checking=true;cadMessage='';cadCode=null;cadRefused=null;ctx.onHistory();if(shown&&cadResult)ctx.render();
  // An edit goes through Studio's one entry point (runCadEdit): a version 5 edit that moves geometry
  // carries the conditions across first, then the transferred document is replayed and recorded.
  // stage 7c section 1.3: a replacement's contacts are matched from the reply on screen and the edit's replay
  const answer=edit?await runCadEdit({history:h,doc,reply:cadResult,request:ctx.request,label,current,
    contacts:contacts&&{match:cadAssembly.applyCadContactMatch,scope:contacts.scope??null}},candidate)
   :await checkCadAt(h,ctx.request,{current});
  if(edit&&answer.doc)candidate=answer.doc;
  // resolves to {ok}: whether the model now on screen is this replay's (a STEP import says so only then)
  if(answer.status==='stale')return {ok:false,stale:true};
  if(answer.ok){
   if(edit){
    const pendingDepth=cadDrafts.get('new-depth');
    doc=candidate;cadDrafts.clear();
    if(answer.reply.stage==='sketch'&&pendingDepth!==undefined)cadDrafts.set('new-depth',pendingDepth);
   }
   cadResult=answer.reply;
   // stage 8 (the structural walk): Messages says what an edit did once it replays; a later, more specific notice
   // (an import's, a run's) replaces it
   const said=edit&&answer.status==='recorded'?answer.label:null;
   if(typeof said?.en==='string'&&typeof ctx.notice==='function')
    ctx.notice(document.documentElement.lang==='ko'?`${said.ko??said.en}: 적용했습니다.`:`${said.en}: done.`);
   // stage 7c section 1.5: a document opened (a new history) lists its inert entries again; a change's rows
   // flag its changed and ambiguous pairs; every answer reads the states again
   // the flags of each step live in its history entry: Undo and Redo restore them with the document
   if(!edit&&contactsHistory!==h){contactsHistory=h;cadContacts.reopen(doc,cadResult);}
   else{
    if(edit&&answer.contacts)cadContacts.afterMatch(answer.contacts,doc,cadAssembly.cadAssemblyNotice(doc)?.interfaces);
    else if(!edit&&h.state?.contacts)cadContacts.restore(h.state.contacts);
    cadContacts.refresh(doc,cadResult);
   }
   h.setState({...(h.state??{}),contacts:cadContacts.snapshot()});
  // the refused document goes along: its path names a command the model on screen may not have
  }else{if(edit&&h.state?.contacts)cadContacts.restore(h.state.contacts);      // a refused choice confirms nothing
   cadMessage=answer.refused;cadCode=answer.code;cadRefused={code:answer.code,params:answer.params??{},path:answer.path??null,doc:edit?candidate:null,
    // the walk of batch 13: the refused edit is named, so that a value typed into its form is not lost without a word
    label:edit&&typeof label?.en==='string'?label:null};}
  checking=false;ctx.onHistory();if(shown)ctx.render();
  // the replay's bodies go along with an accepted answer: a STEP import reads how its surfaces were read
  return answer.ok?{ok:true,bodies:answer.reply?.bodies??[]}:{ok:false};
 }
 const currentComponent=()=>doc.geometry.components[componentName(doc)];
 function startSketch(){
  const material=Object.keys(doc.materials||{})[0];
  if(!check?.domain||checking||refused||!material)return;
  mesh.pane='geometry';pullMode=false;sketch=newSketch(check.domain,material);ctx.render();
  document.querySelector('.sketch-plane')?.focus({preventScroll:true});
 }
 function saveSolid(index,solid){
  const next=structuredClone(doc),features=next.geometry.components[componentName(next)].features;
  features[index]=solid;sketch=null;pullMode=true;section=null;face=null;selection=`feature:${index}`;
  commit(next);
 }
 function emptyWorkspace(){return doc?.name===BLANK3D.title&&currentComponent().features.length===0&&currentComponent().background?.material===null;}
 function canSketch(){return !!check?.domain&&!checking&&!refused&&!!Object.keys(doc.materials||{}).length;}
 function sketchButton(){return `<button type="button" data-start-sketch${canSketch()&&!sketch?'':' disabled'}>Sketch on XY</button>`;}

 let keepProblem={run:null,text:''};      // the refusal the last Keep as material ended with, and its run
 let keptProblem='';            // the refusal the last use of a kept material ended with (Materials)
 let lastNotice=null;            // {text, undo}: a deletion's notice with its Undo
 // the mesh job of slice C: the running job, its last status, the mesh answer shown, the pane shown
 const mesh={job:null,timer:null,status:null,view:null,viewer:null,canvas:null,pane:'geometry'};
 // the runs: the kept records (saved with the model), the server run of each record when this page
 // ran it (cut, probe and CSV need it), the run going, the refusal the last run ended with, the run shown
 const heat={exTime:new Map(),exField:'displacement_magnitude',exScale:1,records:[],live:[],gone:new WeakSet(),fresh:null,liveValues:new Map(),run:null,timer:null,status:null,failure:null,shown:null,viewer:null,canvas:null,cut:null,probe:null,
  time:new Map(),range:'run',frames:new Map(),    // T1: the time index shown per run, the colour range, the live frames fetched
  quantity:'temperature',fields:new Map(),      // J1: the Joule quantity shown, the live field answers fetched
  stressField:'von_mises_stress',               // S1: the field a thermal stress run is coloured by
  preField:'mode_shape_magnitude',   // Natural frequencies under load: the quantity shown, of a mode or of the static state
  mode:new Map(),modeField:'mode_shape_magnitude',   // M1: the mode shown per run, the mode shape quantity
  step:new Map(),nlField:new Map(),   // N1: the load step shown per run, the quantity per nonlinear record format
  curve:new Map(),                    // the load-path curve's axes per run: {x, y} column keys
  attention:false,rotating:new WeakMap(),   // a spinning component's run: the speed, frame and phase shown, per record
  waveField:new Map(),
  teField:'temperature',teSide:new Map()};   // W1: the quantity per electromagnetic or acoustic record format (the entry shown per run is heat.mode)
 // C3: the Compare page's pair (the two records' run ids, view state; not in the file) and its ΔT view
 const compare={a:null,b:null,canvas:null,viewer:null,source:null};
 let section=null;              // the geometry view's section {axis, at} (document units), view state
 let regionsOpen=false;         // U7: the Regions control is open (view state)
 let lastEstimate=null,estimateNote=null;   // Q11: Mesh 1's last estimate {size, tetrahedra} and its change at the same size (view state)
 let outsideBound=false;        // Q4: the page-wide press that closes Regions is bound once
 function closeRegions(box){box.open=false;regionsOpen=false;}
 function closeRegionsOutside(e){const box=globalThis.document.getElementById('m3-regions');if(box&&regionsPressAction(box.open,box.contains(e.target))==='close')closeRegions(box);}
 const typedRows=rowsTyped(VALUE_FORM);  // text typed in a value form of a row of the tree that is not shown
 let applying=null;             // the value form whose own button was pressed
 let pendingFocus=null;         // a Settings field to focus across the renders until the check has answered

 // ---- the document and the check ----
 // doc has every accepted value written plainly (workspace-accepted.mjs); written() is the document as it leaves here
 const keeper=acceptanceKeeper(),written=(d=doc)=>keeper.written(d);
 const plainly=document=>isCadDocument(document)?document:keeper.plainly(document);
 const taken=(document,before=null)=>isCadDocument(document)?document:keeper.taken(document,before);
 let reasonDropped=false;      // the last edit left it untold which item an accepted value's reason belongs to
 async function runCheck(){
  if(isCadDocument(doc)){cadDrafts.clear();cadResult=null;return checkCad(doc);}
  cadContacts.clear();contactsHistory=null;      // stage 7c: the contact flags belong to a CAD document
  const id=++request,asked=doc;checking=true;renderDock();
  let reply;
  try{reply=await ctx.request('/api/model3d/check',{doc:written(),component:componentName(doc)});}
  catch(e){reply={ok:false,refused:'The Studio server could not check the model: '+e.message,code:null,path:null,feature_index:null};}
  if(id!==request)return;
  checking=false;answers++;
  if(reply.ok){check=reply;refused=null;lastGood=reply.display;lastDomain=reply.domain||lastDomain;if(reply.route)routeMemo={route:editRoute(reply.route,reply),basis:routeBasis(asked)};
   // Q11: the estimate's change at the same mesh settings is said until the settings change or the estimate changes again
   if(reply.mesh?.ok&&reply.mesh.estimate){const now={settings:meshSettings(doc),tetrahedra:cellCount(reply.mesh.estimate)};
    const c=estimateChange(lastEstimate,now);if(c)estimateNote=c;else if(lastEstimate?.settings!==now.settings)estimateNote=null;lastEstimate=now;}}
  else refused=reply;
  if(shown)ctx.render();
  pendingFocus=null;
 }
 function commit(next,{record=true}={}){
  if(lastNotice?.refusal||lastNotice?.error)lastNotice=null;      // what an earlier entry was refused for
  heat.fresh=null;                 // an edit: the run just finished is no longer "up to date" news
  applying?.reset?.();             // applied: what was typed ("0" for "0 s") is no text still to apply
  doc=taken(next,doc&&!isCadDocument(doc)?doc:null);reasonDropped=!!keeper.dropped();if(record&&history.record(doc))ctx.onHistory();
  drafts.clear();runCheck();if(shown)ctx.render();
 }
 function open(document,{asTitle=CARD3D.title,runs=[],card:from,cadReplay=null}={}){
  ++request;checking=false;cadPanel.reset(runs.at(-1));cadDrafts.clear();cadResult=cadReplay;cadMessage='';cadCode=null;cadRefused=null;cancelPull?.();sketch=null;pullMode=false;lastDomain=null;
  card=from===undefined?card3dOf(document)?.id??null:from;
  stopJob();stopRun();mesh.status=null;mesh.view=null;mesh.pane='geometry';lastEstimate=null;estimateNote=null;
  heat.records=runs.slice(-MAX_RUNS);heat.live=heat.records.map(()=>null);heat.liveValues=new Map();heat.time=new Map();heat.exTime=new Map();heat.frames=new Map();heat.status=null;heat.failure=null;heat.shown=null;heat.cut=null;heat.probe=null;section=null;
  keeper.open({});doc=taken(JSON.parse(JSON.stringify(document)));title=asTitle;history=new Model3dHistory(doc,undefined,isCadDocument(doc)?OPEN_LABEL:null);
  // a remembered route (routeMemo) is this model's only, so it goes with the rest of the previous model
  check=null;refused=null;lastGood=null;routeMemo=null;selection='geometry';face=null;hidden=new Set();drafts.clear();typedRows.forget();lastNotice=null;
  if(!isCadDocument(doc)&&doc.name===BLANK3D.title&&!currentComponent().features.length&&Object.values(currentComponent().domain).every(Number.isFinite))
   sketch=newSketch(currentComponent().domain,Object.keys(doc.materials)[0]);
  inProject=true;shown=true;ctx.onShow?.();ctx.ui.page='Model';const checked=cadReplay?null:runCheck();ctx.render();
  ctx.onOpened?.();      // R2: the app takes this as the model's opened state (browser recovery's baseline)
  return checked;        // a CAD document's check: resolves to {ok} (see checkCad)
 }
 const korean=()=>globalThis.document?.documentElement?.lang==='ko';
 // ---- the tree ----
 /** The refusal the last run ended with, when it is of the model shown; a later edit does not inherit it. */
 const failureHere=()=>heat.failure&&canonicalJson(heat.failure.document)===canonicalJson(doc)?heat.failure:null;
 function rows(){const failure=failureHere();   // J1: a failed run's mark
  const items=treeRows(doc,check,refused,WORDS,{runs:heat.records,checking,failure});
  if(emptyWorkspace()&&!refused){
   const row=items.find(item=>item.key==='mesh');
   if(row){row.note='Waiting for a solid';row.problem=false;}
  }
  return items;}
 /** The mesh route of the current document, from its own check answer only (null until it arrives). */
 // the rule fixed temperatures are edited by (editRoute: one key per face where the component takes no selections)
 function routeNow(){return editRoute(answeredRoute(check,checking,refused),check);}
 function drawTree(){
  const host=$('tree'),had=treeFocus(host,treeView);host.innerHTML=tree();
  host.querySelectorAll('[data-m3-node]').forEach(b=>{
   b.onclick=()=>choose(b.dataset.m3Node);
   b.addEventListener('keydown',e=>{
    const m=/^feature:(\d+)$/.exec(b.dataset.m3Node);
    if(m&&e.altKey&&(e.key==='ArrowUp'||e.key==='ArrowDown')){e.preventDefault();e.stopPropagation();move(+m[1],e.key==='ArrowUp'?-1:1);}
   },true);
  });
  bindTree(host,treeView,drawTree);restoreTreeFocus(host,treeView,had);markRows(host,typedRows,'data-m3-node');
 }
 function tree(){
  const page=ctx.ui.page,all=rows();
  // Y7: the accessible name is the visible label; the note (and a problem) describe it
  const noteId=r=>`m3-note-${r.key.replace(/[^A-Za-z0-9_-]/g,'_')}`;
  const described=r=>[r.problem?noteId(r)+'-problem':'',r.note?noteId(r):''].filter(Boolean).join(' ');
  const item=r=>`<button type="button" data-m3-node="${esc(r.key)}"${r.key.startsWith('selection:')?' translate="no"':''} ${itemAttributes(r.level,page==='Model'&&selection===r.key)} aria-label="${esc(r.labelKo&&korean()?r.labelKo:r.label)}"${described(r)?` aria-describedby="${described(r)}"`:''} class="${r.level>2?'tree-child':''}${r.problem?' has-problem':''}">`+
   `<span class="tree-node-mark" aria-hidden="true">${r.key.startsWith('feature:')?'▣':r.key==='form'?'◆':r.key==='mesh'?'▦':r.key==='heat'?'∿':r.key==='study'?'▷':r.key.startsWith('run:')?'▤':'·'}</span><span class="tree-label"${r.labelKo?` data-cad-ko="${esc(r.labelKo)}"`:''}>${esc(r.label)}</span>`+
   (r.problem?`<span class="problem-badge" id="${noteId(r)}-problem" role="img" aria-label="problem: ${esc(problemText())}" title="${esc(problemText())}">!</span>`:'')+
   (r.note?`<span class="m3-note"${['materials','parameters'].includes(r.key)?' translate="no"':''}${r.noteKo?` data-cad-ko="${esc(r.noteKo)}"`:''} id="${noteId(r)}">${esc(r.note)}</span>`:'')+`</button>`;
  // Component 1 · 3D · <unit> is the group heading; Parameters, Geometry 1 and Materials sit in it
  const head=all.find(r=>r.key==='component'),name='Component 1';
  return `<div class="pane-title"><span>Model builder</span><span class="pane-detail">3D model</span></div>${treeOpen()}`+
   `<section class="tree-group" role="none">${groupHeading(name,!treeView.collapsed.has(name),head.label)}${all.filter(r=>r.key!=='component').map(item).join('')}</section></div>`+
   `<div class="capability-card"><span class="capability-dot" aria-hidden="true"></span><strong>3D steady heat (experimental)</strong><p>${esc(MODEL3D_CAPABILITY)}</p></div>`;
 }
 function choose(key){
  // Y6b-1: opening a node that names faces (a fixed temperature or a selection) ends the pick, and the
  // view lights that node's faces; other nodes keep it (Heat transfer's Use picked face reads it)
  if(nodeBoundary(key)){face=null;for(const x of [viewer,mesh.viewer,heat.viewer])x?.select(null);}
  selection=key;ctx.ui.page='Model';
  const m=/^run:(\d+)$/.exec(key);if(m)showRun(+m[1]-1);
  ctx.render();
 }
 // the refusal a tree mark stands for: the shape's, else the one that blocks meshing, else the reader's
 function problemText(){return refused?refusalMessage(refused).text:meshRefusal(check)?.refused||(check?.run?.ok===false&&(heatOf(doc)||solidOf(doc)||nonlinearOf(doc)||thermoOf(doc)||prestressedOf(doc))?check.run.refused:'');}

 // ---- edits ----
 function move(i,delta){try{commit(moveFeature(doc,i,delta));selection=`feature:${i+delta}`;ctx.render();focusRow(selection);}catch(e){ctx.notice(e.message);}}
 function focusRow(key){const b=$('tree')?.querySelector(`[data-m3-node="${CSS.escape(key)}"]`);if(b){b.tabIndex=0;b.focus();}}
 function remove(i){
  const f=doc.geometry.components[componentName(doc)].features[i];
  const moved=movingEdit(doc,deleteFeature(doc,i));      // a moving conductor's body stays: the page edits no motion
  if(moved.problem){lastNotice={text:moved.problem,undo:false,refusal:true};renderDock();return;}
  const text=deletedText(doc,i);commit(moved.doc);selection='geometry';lastNotice={text,undo:true};ctx.render();
 }
 const componentOf=()=>doc.geometry.components[componentName(doc)];
 function fieldInput(field){
  if(field.kind==='choice')return choiceInput(field,esc);
  // Q2: each input is named by its label alone (aria-labelledby: "cx", not "cx = 0.8 m Restore …"), so
  // getByLabel('cx') finds it; a length shows the component's unit beside its box where it applies
  // (lengthFieldHtml), and the unit, the note and a draft's problem describe the input
  if(field.kind==='fixed'){const id='m3f-'+field.key.replace(/[^A-Za-z0-9]/g,'-');
   return `<label class="m3-field" for="${id}"><span id="${id}-label">${esc(field.label)}</span><input id="${id}" aria-labelledby="${id}-label" value="${esc(field.value)}" readonly aria-readonly="true"></label>`;}
  const key=field.key,draft=drafts.get(key),value=draft?draft.raw:getField(doc,key);
  const shownValue=value===null||value===undefined?'':String(value);
  const si=field.kind==='length'&&!draft?fieldNote(doc,key):'';
  const id='m3f-'+key.replace(/[^A-Za-z0-9]/g,'-');
  if(field.kind==='length')return lengthFieldHtml({id,key,label:field.label,optional:!!field.optional,value:shownValue,
   unit:shownUnit(componentOf().length_unit),note:si,problem:draft?.problem??'',invalid:!!draft});
  const input=`<input id="${id}" aria-labelledby="${id}-label"${draft?` aria-describedby="${id}-note"`:''} data-m3-field="${esc(key)}" value="${esc(shownValue)}" spellcheck="false"${draft?' aria-invalid="true" class="invalid"':''}>`;
  return `<label class="m3-field" for="${id}"><span><span id="${id}-label">${esc(field.label)}</span>${field.optional?' (optional)':''}</span>${input}`+
   `<small class="m3-si" id="${id}-note">${esc(draft?draft.problem:field.kind==='material'?conductorNote(doc,value):'')}</small>${draft?`<button type="button" data-m3-restore="${esc(key)}">Restore last valid value</button>`:''}</label>`;
 }
 function settings(){
  const comp=doc.geometry.components[componentName(doc)];
  const m=/^feature:(\d+)$/.exec(selection);
  if(selection==='parameters')return parametersTable();
  if(selection==='domain')return `<h3>Domain</h3><p class="muted">Lengths in ${esc(shownUnit(comp.length_unit))}; a number, a quantity, a parameter or an expression.</p>`+fieldsOf(doc,'domain').map(fieldInput).join('');
  if(selection==='component')return `<h3>Component 1</h3><p>A 3D component in ${esc(shownUnit(comp.length_unit))}. Feature numbers show the order; a later feature wins where features overlap.</p>`;
  if(m){
   const i=+m[1],f=comp.features[i];if(!f)return '';
   const row=check?.features?.[i];
   return `<h3>${esc(featureLabel(f,i))}</h3>${row?.text?`<p class="m3-coverage">${esc(row.text)}</p>`:''}`+
    `<div class="m3-actions"><button type="button" data-m3-act="up"${i===0?' disabled':''}>Move up</button><button type="button" data-m3-act="down"${i===comp.features.length-1?' disabled':''}>Move down</button>`+
    `<button type="button" data-m3-act="duplicate">Duplicate</button><button type="button" data-m3-act="delete">Delete</button></div>`+
    `<p class="muted">Alt+Up and Alt+Down move the feature in the tree. A later feature takes the space it shares with an earlier one.</p>`+
    fieldsOf(doc,selection).map(fieldInput).join('')+
    (f.type==='layers'?`<div class="m3-actions">${f.layers.map((l,j)=>`<button type="button" data-m3-unlayer="${j}"${f.layers.length<=1?' disabled':''}>Remove layer ${esc(l.name)}</button>`).join('')}<button type="button" data-m3-layer${f.layers.length>=32?' disabled':''}>Add layer</button></div>`:vertexActions(f,esc));
  }
  if(selection==='geometry')return `<h3>Geometry 1</h3><p>${plural(comp.features.length,'feature')} in ${esc(shownUnit(comp.length_unit))}. Add feature:</p><div class="m3-add">`+
   FEATURE_TYPES.map(t=>`<button type="button" data-m3-add="${t.type}">${t.label}</button>`).join('')+`</div>`;
  {const m=/^selection:(.+)$/.exec(selection);const comp2=doc.geometry.components[componentName(doc)];
   // Y6b-4: the server's faces for the selection; while the check runs, no count it cannot back
   if(m&&comp2.selections?.[m[1]]){const n=m[1],ids=lastGood?resolvedFaces(lastGood,doc,check,n):[];
    return `<h3>Selection ${esc(n)}</h3><p><span class="m3-sel-entry" translate="no">${esc(JSON.stringify(comp2.selections[n]))}</span></p>`+
     ((check?.selections||[]).find(s=>s.name===n)?.kind==='region'?`<p id="m3-sel-faces" class="muted">A region selection: it names cells, not faces, so no face is lit.</p>`:
      checking?`<p id="m3-sel-faces" class="muted">Checking the faces…</p>`:selectionRefusal(check,n)?`<p id="m3-sel-faces" class="muted">${esc(selectionRefusal(check,n))}</p>`:`<p id="m3-sel-faces">${ids.length===1?'1 face':`${ids.length} faces`}${ids.length?`: ${ids.map(i=>`face ${i}`).join(', ')}`:''}; lit in the view.</p>`)+
     // a fixed temperature's own selection is edited and deleted only through its feature
     (selectionLock(doc,n)?`<p id="m3-sel-locked">${esc(selectionLock(doc,n))}</p><button type="button" id="m3-sel-owner" data-m3-open-node="heat:fixed:${esc(selectionOwner(doc,n).key)}">Open Fixed temperature ${selectionOwner(doc,n).n}</button>`:
     (listedNames(comp2.selections[n])?selectionList(listedNames(comp2.selections[n]),n):'')+
     (deleteSelectionProblem(doc,n)?`<p class="muted" id="m3-sel-used">${esc(deleteSelectionProblem(doc,n))}</p>`:`<button type="button" data-m3-unselect="${esc(n)}">Delete</button>`));}
   // gone after an Undo or Redo, until the check names the route its feature is followed on (followedNode)
   if(m)return `<h3>Selection ${esc(m[1])}</h3><p id="m3-sel-faces" class="muted">Checking the faces…</p>`;}
  if(selection==='form'){
   if(refused)return `<h3>Form result</h3><p class="m3-refused">${esc(refusalMessage(refused).text)}</p>`;
   const sel=comp.selections||{};
   return `<h3>Form result</h3>`+(check?`<p>${plural(check.regions.length,'region')} · ${plural(check.display.faces.length,'face')}: the faces are listed under the view.</p><ul>${check.regions.map(r=>`<li><code>${esc(r.name)}</code> ${esc(r.void?'void':r.material)} · ${Number(r.volume.toPrecision(6))} ${esc(shownUnit(comp.length_unit))}³</li>`).join('')}</ul>`:'<p class="muted">Checking…</p>')+
    `<h4>Selections</h4>`+(Object.keys(sel).length?`<ul>${Object.entries(sel).map(([n,s])=>`<li data-m3-selection="${esc(n)}"><code>${esc(n)}</code> <span class="m3-sel-entry" translate="no">${esc(JSON.stringify(s))}</span> <button type="button" data-m3-unselect="${esc(n)}">Delete</button></li>`).join('')}</ul>`:'<p class="muted">Pick a face in the view or the faces list, then Use for → New selection.</p>');
  }
  if(selection==='mesh'){
   const off=refused?null:meshRefusal(check),est=!refused&&check?.mesh?.ok?check.mesh.estimate:null;
   return `<h3>Mesh 1</h3><p id="m3-estimate">${esc(off?(meshRefusalText(off,'')!==off.refused?'Mesh is not available: see Messages.':'Mesh is not available: '+off.refused):est?studioEstimateText(est)+estimateChangeText(estimateNote):refused?'The geometry cannot be formed: fix the problem shown in Messages.':'Checking…')}</p>`+
    `<p class="muted">The mesh runs in a separate process on the Studio server; Cancel meshing ends it and keeps nothing. The mesh is not saved in the project file: mesh again after opening it.</p>`+
    elementsHtml(doc,esc)+fieldsOf(doc,'mesh').map(fieldInput).join('')+
    (mesh.view&&keptMeshLabel(mesh.view,check)?`<h4 id="m3-kept-mesh">${esc(keptMeshLabel(mesh.view,check))}</h4>`:'')+
    (mesh.view?`<dl class="m3-mesh-stats">${(cellRows(mesh.view.stats)||statsRows(mesh.view)).map(([k,v])=>`<dt>${esc(k)}</dt><dd>${esc(v)}</dd>`).join('')}</dl>`:'');
  }
  if(prestressedOf(doc)&&(selection.startsWith('pre')||selection==='materials'))return prestressedSettings();
  if(selection==='materials'&&moistureOf(doc))return moistureSettings('materials');
  if(selection==='materials'&&isCellKind(waveOf(doc)?.type))return cellPage(doc,waveOf(doc),'wave:material',{esc});
  if(thermoOf(doc)&&(selection==='materials'||selection==='study'||/^te(:|$)/.test(selection)))return thermoPage();
  if(selection==='materials'||selection==='heat:k')return conductivityTable()+(isTransient(doc)?capacityTable():'');
  if(selection==='heat:c')return capacityTable();
  if(selection==='heat:initial')return `<h3>Initial temperature</h3><p class="muted">Uniform at t = 0, 1 to 2000 K; at t = 0 it must equal every fixed temperature.</p>`+heatField('initial','T0','Initial temperature',heatOf(doc)?.initial_temperature??'');
  if(waveOf(doc)&&selection.startsWith('wave'))return waveSettings();     // W1
  if(explicitOf(doc)&&(selection==='ex'||selection.startsWith('ex:')||selection==='study'||selection==='materials'))return explicitSettings();     // X1
  if(nonlinearOf(doc)&&(selection.startsWith('solid')||selection.startsWith('nl:')))return nonlinearSettings();     // N1
  if(solidOf(doc)&&selection.startsWith('solid'))return solidSettings();     // E1, M1
  if(isStress(doc)&&(selection.startsWith('mech')||selection.startsWith('mph')))return stressSettings();     // S1
  if(selection.startsWith('elec')||selection.startsWith('mph'))return jouleSettings();     // J1
  if(selection.startsWith('heat')||selection==='study'||selection==='results'||selection.startsWith('run:'))return heatSettings();
  return '';
 }
 // Y6b: a feature's Selection list: each listed name with its faces and Remove, and Add picked face
 function selectionList(names,owner,fixed=false){
  const f=pickedFace();
  return `<section class="m3-sel-list" id="m3-sel-list" aria-label="Selection of ${esc(owner)}"><h4>Selection</h4><ul>`+
   // each name resolved on the document's route (an extrude side such as left is its x0 face); none while a check runs
   names.map(n=>{const ids=lastGood&&!checking?resolvedFaces(lastGood,doc,check,n,routeNow()):[];
    return `<li data-m3-sel-item="${esc(n)}"><code>${esc(n)}</code> <small>${esc(ids.map(i=>`face ${i}`).join(', '))}</small>`+
     (names.length>1?` <button type="button" data-m3-sel-remove="${esc(n)}" aria-label="Remove ${esc(n)}">Remove</button>`:'')+`</li>`;}).join('')+
   `</ul>`+(fixed&&faceRouteProblem(routeNow(),{checking,refused})?`<p id="m3-sel-add-route" role="note">${esc(faceRouteProblem(routeNow(),{checking,refused}))}</p>`:
   !fixed&&!takesSelections(check)?`<p id="m3-sel-add-route" role="note">${esc(NO_SELECTIONS)}</p>`:
   `<button type="button" id="m3-sel-add"${f?'':' disabled'} aria-describedby="m3-sel-add-why">Add picked face</button>`+
   `<small id="m3-sel-add-why">${f?'':'Pick a face in the view first.'}</small>`)+`</section>`;
 }
 function heatField(kind,key,label,value){
  const d=drafts.get(`${kind}:${key}`),id=`m3h-${kind}-${key.replace(/[^A-Za-z0-9]/g,'-')}`;
  return `<label class="m3-field" for="${id}"><span id="${id}-label">${esc(label)}</span><input id="${id}" aria-labelledby="${id}-label" data-m3-heat="${kind}" data-m3-key="${esc(key)}" value="${esc(d?d.raw:value)}" spellcheck="false"${d?` aria-invalid="true" aria-describedby="${id}-note" class="invalid"`:''}>`+
   `<small class="m3-si" id="${id}-note">${esc(d?d.problem:'')}</small>${d?`<button type="button" data-m3-restore="${esc(kind+':'+key)}">Restore last valid value</button>`:''}</label>`;
 }
 function conductivityTable(){
  const three=[undefined,...CONDUCTIVITY_KINDS].includes(heatOf(doc)?.type);
  return `<h3>${selection==='heat:k'?'Thermal conductivity':'Materials'}</h3><p class="muted">Heat transfer (3D) takes each region's thermal conductivity from its material${three?`: ${esc(DW.one_or_three)}, such as 18, 18, 0.35 W/(m K)`:''}.</p>`+directionRefusal()+
   Object.entries(doc.materials||{}).map(([n,p])=>heatField('k',n,`${n}, k`,shownValue(p.thermal_conductivity))+(p.orthotropic&&!isStress(doc)?recordInputs(n):'')).join('')+(isStress(doc)?'':axesInputs());
 }
 // the orthotropic records and the material axes (workspace-model3d-directions.mjs), on every page that reads them
 const regionsNow=()=>lastGood?.regions||[];
 const recordInputs=n=>recordFields(doc,n,{field:(key,label,value)=>heatField('rec',key,label,value),esc});
 const axesInputs=(only=null)=>axesSection(doc,regionsNow(),{esc},only);
 // what the reader says of values it judges together (a limit of a Poisson ratio), beside them
 const directionRefusal=()=>check?.run?.ok===false&&/\.orthotropic(\.|$)|\.material_axes|\.thermal_conductivity/.test(check.run.path||'')?`<p class="m3-refused">${esc(check.run.refused)}</p>`:'';
 function capacityTable(){
  return `<h3>Heat capacity</h3><p class="muted">The time-dependent study takes each region's heat capacity (J/(m³ K), 1e3 to 1e8) from its material.</p>`+
   Object.entries(doc.materials||{}).map(([n,p])=>heatField('c',n,`${n}, heat capacity`,p.volumetric_heat_capacity??'')).join('');
 }
 // T1: Steady or Time dependent, and the times (a range or a list)
 function studyControls(){
  const tr=isTransient(doc),t=timesOf(doc),d=drafts.get('times:study');
  return `<div class="m3-actions" role="group" aria-label="Study">${[['steady','Steady'],['transient','Time dependent']].map(([k,l])=>`<button type="button" data-m3-study="${k}" aria-pressed="${(k==='transient')===tr}"${heatOf(doc)?'':' disabled'}>${l}</button>`).join('')}</div>`+
   (tr?`<form class="m3-heat-add" data-m3-times><fieldset><legend>Times</legend><label>from <input name="start" value="${esc(t.length?showTime(t[0],t):'0 s')}" spellcheck="false"></label>`+
    `<label>to <input name="stop" value="${esc(t.length?showTime(t[t.length-1],t):'1 s')}" spellcheck="false"></label><label>in <input name="steps" value="${t.length?t.length-1:10}" inputmode="numeric"> steps</label>`+
    `<label>or a list <input name="list" value="${esc(unevenTimesText(doc))}" spellcheck="false" placeholder="0, 1 ms, 2 ms"></label><button type="submit">Set times</button></fieldset></form>`+
    `<p class="m3-si" id="m3-times-why">${esc(d?d.problem:`${t.length} times; at most 200. The slider shows these times exactly.`)}</p>`:'');
 }
 // thermoelectric devices: the settings of a node, a run's page, the live answers it needs
 function thermoPage(){
  const failure=heat.failure&&canonicalJson(heat.failure.document)===canonicalJson(doc)?heat.failure:null,row=thermoRows(doc,refused?null:check,failure).find(r=>r.key===selection);
  const kept=keptRunFor(written(),heat.records),why=runReason({drafts:drafts.size,refused,check,running:!!heat.run,doc,failure:heat.failure},WORDS);
  return thermoSettings(doc,selection,{drafts,refused:row?.problem?(check?.run?.ok===false?check.run.refused:failure?.message??null):null,reason:kept>=0?keptRunText(kept,heat.fresh):why||'Ready to run.'});
 }
 const shownThermoTime=i=>{const r=heat.records[i];return isThermoTimed(r)?(heat.time.get(i)??thermoTimes(r).length-1):null;};
 const thermoField=i=>isThermoTimed(heat.records[i])&&/magnitude$/.test(heat.teField)?'temperature':heat.teField;
 const thermoKey=i=>`${heat.live[i]}:te:${thermoField(i)}:${shownThermoTime(i)}`;
 const thermoDrawn=i=>thermoSurface(heat.records[i],thermoField(i),shownThermoTime(i),{live:heat.live[i]?heat.fields.get(thermoKey(i))||null:null,mode:heat.range});
 function thermoDeviceRunPage(i,rec){
  const r=rec,unit=shownUnit(runLengthUnit(rec));
  return thermoRunPage(i+1,r,{i:shownThermoTime(i),field:thermoField(i),side:heat.teSide.get(r.run)??'',mode:heat.range,live:heat.live[i],same:keptRunFor(written(),heat.records)===i,unit,
   probe:heat.probe&&{point:heat.probe.point,text:{en:heat.probe.text??'',ko:heat.probe.ko??heat.probe.text??''}},lang:korean()?'ko':'en'});
 }
 async function showThermo(i,{time=null,field=null,focus=null}={}){
  if(time!==null)heat.time.set(i,time);
  if(field!==null)heat.teField=field;
  heat.cut=null;heat.viewer?.setCut(null);
  const r=heat.records[i],live=heat.live[i],f=thermoField(i),ti=shownThermoTime(i),key=thermoKey(i);
  if(live&&isThermoTimed(r)&&!heat.fields.has(key)&&(f==='temperature'?!holdsTime(r,ti):ti>0)){
   try{heat.fields.set(key,await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?time=${ti}${f==='temperature'?'':`&field=${f}`}`)));}
   catch(e){if(!runGone(i,live,e))lastNotice={text:e.message,undo:false,refusal:true};}
  }
  ctx.render();if(focus)document.getElementById(focus)?.focus();
 }
 function heatSettings(){
  const h=heatOf(doc),reason=runReason({drafts:drafts.size,refused,check,running:!!heat.run,doc,failure:heat.failure},WORDS);
  if(selection==='heat'){
   const regions=editableRegions(check);
   return `<h3>Heat transfer (3D)</h3><p class="muted">Steady heat conduction (thermal.steady3d). Every outer face without a fixed temperature is insulated.</p>`+
    (check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:'')+
    `<form class="m3-heat-add" data-m3-add-fixed><label>Fixed temperature on <input name="name" value="z0" spellcheck="false" aria-label="boundary name"></label>`+
    // Y6: the boundary name from the face picked in the view (the Use for rule), with a line saying so
    `<button type="button" id="m3-fixed-from-face"${pickedFace()?'':' disabled'} aria-describedby="m3-fixed-from-face-why">Use picked face</button>`+
    `<label>at <input name="value" value="300 K" spellcheck="false"></label><button type="submit">Add fixed temperature</button>`+
    `<small id="m3-fixed-from-face-why">${pickedFace()?'':'Pick a face in the view first.'}</small></form>`+
    (isJoule(doc)?'<p class="muted">A Joule run is heated by its current only; it takes no heat source of its own.</p>':
     `<div class="m3-actions"><button type="button" data-m3-electric="add"${heatOf(doc)?.type==='thermal.steady3d'?'':' disabled'}>Add Electric currents</button>`+
     `<button type="button" data-m3-mechanics="add"${heatOf(doc)?.type==='thermal.steady3d'?'':' disabled'}>Add Solid mechanics</button></div>`)+   // S1
    (isJoule(doc)?'':`<form class="m3-heat-add" data-m3-add-source><label>Heat source in <select name="region" aria-label="region">${regions.map(r=>`<option>${esc(r)}</option>`).join('')}</select></label><label>of <input name="value" value="1e12 W/m^3" spellcheck="false"></label><button type="submit"${regions.length?'':' disabled'}>Add heat source</button></form>`)+
    (h?'':'<p>No heat physics yet: add a fixed temperature.</p>')+
    `<div class="m3-actions" role="group" aria-label="Other physics"><button type="button" data-m3-solid="structure">${esc(SW.add_structure)}</button>`+   // E1, M1
    `<button type="button" data-m3-solid="modes">${esc(SW.add_modes)}</button>`+
    `<button type="button" data-m3-solid="prestressed">${esc(PW().add)}</button>`+
    `<button type="button" data-m3-nl="contact">${esc(NW.add_contact)}</button><button type="button" data-m3-nl="plasticity">${esc(NW.add_plasticity)}</button>`+
    `<button type="button" data-m3-nl="hyper">${esc(NW.add_hyper)}</button><button type="button" data-m3-nl="finite">${esc(NW.add_finite)}</button>`+   // N1
    `<button type="button" data-m3-ex="add">${esc(XW.add)}</button>`+   // X1
    [[DRIVEN,VW.add_driven],[INDUCTION,VW.add_induction],[PRESSURE,VW.add_pressure],[AMODES,VW.add_modes],
     [MAGNETOSTATICS,VW.add_magnetostatics],[EDDY,VW.add_eddy],[PIEZO_MODES,VW.add_piezo_modes],[PIEZO_HARMONIC,VW.add_piezo_harmonic],
     [TOPOLOGY,VW.add_topology],[STOKES3D,VW.add_stokes3d],[NAVIER_STOKES3D,VW.add_navier_stokes3d],[MOISTURE,OW.add_moisture],[HYGROTHERMAL,OW.add_hygrothermal]].map(([k,l])=>`<button type="button" data-m3-wave="${k}">${esc(l)}</button>`).join('')+`</div>`;   // W1
  }
  let m=/^heat:fixed:(.+)$/.exec(selection);
  // without a route for the current document (a check running, or the geometry refused) the page keeps the key's
  // Temperature, grouped as the last answered route grouped it; faces and Delete wait, and the words say why
  if(m&&h?.prescribed_temperature?.[m[1]]!==undefined&&!routeNow()){
   const f=fixedPageWithoutRoute(doc,m[1],routeMemo,{checking,refused});
   return `<h3>Fixed temperature</h3><p>On ${f.names.map(n=>`<code>${esc(n)}</code>`).join(', ')}.</p>`+
    (f.selection?`<p class="muted" id="m3-fixed-key">Key: <code>${esc(f.key)}</code></p>`:'')+heatField('fixed',f.key,'Temperature',f.value)+
    (f.oneKey?`<p class="muted" id="m3-fixed-one-key" role="note">${esc(f.oneKey)}</p>`:'')+
    `<p class="muted" id="m3-fixed-wait" role="note">${esc(f.words)}</p>`;}
  if(m&&h?.prescribed_temperature?.[m[1]]!==undefined){const f=fixedFeatures(doc,routeNow(),lastGood,check).find(x=>x.key===m[1]);
   if(f)return `<h3>Fixed temperature</h3><p>On ${f.names.length===1?`<code>${esc(f.names[0])}</code>`:`${f.faces?f.faces.length:f.names.length} faces`}.</p>`+
    (f.selection?`<p class="muted" id="m3-fixed-key">Key: <code>${esc(f.key)}</code></p>`:'')+heatField('fixed',f.key,'Temperature',f.value)+
    (f.readOnly?`<section class="m3-sel-list" id="m3-sel-list" aria-label="Selection of Fixed temperature ${f.n}"><h4>Selection</h4>`+
     `<p class="muted" id="m3-fixed-readonly" role="note">${esc(fixedReadOnlyText(f.selection))}</p>`+
     `<p id="m3-fixed-faces">${checking||!f.faces?'Checking the faces…':esc(f.faces.map(i=>`face ${i}`).join(', '))}</p></section>`
     :selectionList(f.names,`Fixed temperature ${f.n}`,true))+
    `<div class="m3-actions"><button type="button" data-m3-unfixed="${esc(f.key)}">Delete</button></div>`;}
  m=/^heat:source:(.+)$/.exec(selection);
  if(m&&h?.heat_source_density!==undefined){const v=typeof h.heat_source_density==='object'?h.heat_source_density[m[1]]:h.heat_source_density;
   const w=sourceWindow(doc),t=timesOf(doc);
   return `<h3>Heat source</h3><p>In <code>${esc(m[1])}</code>.</p>`+heatField('source',m[1],'Heat source density',v??'')+`<div class="m3-actions"><button type="button" data-m3-unsource="${esc(m[1])}">Delete</button></div>`+
    (isTransient(doc)?`<form class="m3-heat-add" data-m3-window><fieldset><legend>On</legend><label><input type="radio" name="when" value="always"${w?'':' checked'}> always</label>`+
     `<label><input type="radio" name="when" value="window"${w?' checked':''}> from <input name="on" value="${esc(w?showTime(w[0],t):'')}" aria-label="on at"></label><label>to <input name="off" value="${esc(w?showTime(w[1],t):'')}" aria-label="off at"></label>`+
     `<button type="submit">Set</button></fieldset></form><p class="muted">Both ends are study times; every heat source shares this window.</p>`:'');}
  if(selection==='heat:insulated')return `<h3>Insulated</h3><p>Every outer face that no fixed temperature names is insulated (no heat crosses it).</p>`;
  if(selection==='study'){const i=keptRunFor(written(),heat.records),plan=studyPlanHtml(treeRows(doc)),why=`<p id="m3-study-why">${esc(i>=0?keptRunText(i,heat.fresh):reason||'Ready to run.')}</p>`;
   if(moistureOf(doc))return moistureSettings('study')+plan+why;
   if(isRotating(waveOf(doc)?.type))return rotatingStudy(doc)+plan+why;
   if(!heatOf(doc)&&Object.keys(doc.physics||{}).length)return `<h3>${esc(studyRow(doc).label)}</h3>`+plan+why;
   return `<h3>${esc(studyRow(doc).label)}</h3>`+studyControls()+plan+
    `<p id="m3-study-conditions">${esc(studyConditionsText(doc,refused?null:check))}</p>`+why;}      // Q12: the heat kinds'
  if(selection==='results')return `<h3>Results</h3>`+(heat.records.length?`<ul>${heat.records.map((r,i)=>`<li>Run ${i+1}: ${isThermoRecord(r)?sayBoth(thermoCompleteText(i+1,r)):esc(isPrestressedRecord(r)?prestressedListText(r):isWaveRecord(r)?(waveValueRows(r.values,r.result)[0]||[]).join(' '):recordKind(r.result)===MODES_RECORD?frequencyRows(r.values).map(x=>x[1]).slice(0,3).join(', '):recordKind(r.result)===ELASTIC_RECORD?structureValueRows(r.values,plainly(r.document))[0]?.[1]??'':isNonlinearRecord(r)?nonlinearValueRows(r.values,plainly(r.document),r.result)[0]?.[1]??'':isTransientRecord(r)?`Tmax ${Number(Math.max(...r.values.maximum_temperature.values).toPrecision(6))} K over ${recordTimes(r).length} times`:valuesRows(r.values,runLengthUnit(r))[0][1])}</li>`).join('')}</ul>`:'<p class="muted">No run yet: press Run.</p>')+
   `<p class="muted">Up to ${MAX_RUNS} runs are kept with the model and saved with it.</p>`;
  m=/^run:(\d+)$/.exec(selection);
  if(m){const i=+m[1]-1,r=heat.records[i];if(!r)return '';
   const noted=warningsHtml(r.warnings)+evidenceHtml(r.document);
   if(isThermoRecord(r))return noted+thermoDeviceRunPage(i,r);
   if(isTransientRecord(r))return noted+transientRunPage(i,r);
   if(r.result===JOULE_RECORD)return noted+jouleRunPage(i,r);
   if(r.result===STRESS_RECORD)return noted+stressRunPage(i,r);     // S1
   if(recordKind(r.result)===ELASTIC_RECORD)return noted+structureRunPage(i,r);     // E1
   if(recordKind(r.result)===MODES_RECORD)return noted+modesRunPage(i,r);     // M1
if(isPrestressedRecord(r))return noted+loadedModesRunPage(i,r);
   if(isNonlinearRecord(r))return noted+nonlinearRunPage(i,r);     // N1
   if(isWaveRecord(r))return noted+waveRunPage(i,r);     // W1
   if(isExplicitRecord(r))return noted+explicitRunPage(i,r);     // X1
   const unit=runLengthUnit(r),live=heat.live[i],u=shownUnit(unit);
   const same=keptRunFor(written(),heat.records)===i;
   return noted+`<h3>Run ${i+1} · Temperature</h3>`+
    `<table class="m3-values" id="m3-values"><tbody>${valuesRows(withExtremes(r.values,live&&heat.liveValues?.get(live)),unit,{document:plainly(r.document),expected:expectedHeatRate(plainly(r.document)),sources:heatSourceRegions(plainly(r.document))}).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
    `<p class="muted" id="m3-sign">${esc(HEAT_RATE_SIGN)}</p>`+
    `<p class="muted">Mesh: ${esc(meshText(r.mesh))}.${same?' These are the current inputs.':' The inputs have changed since this run.'}</p>`+(otherMeshText(heat.records,i)?`<p class="m3-notice" id="m3-run-other-mesh" role="note">${esc(otherMeshText(heat.records,i))}</p>`:'')+
    `<div class="m3-actions">${same?'':'<button type="button" data-m3-run-act="inputs">Use this run\'s inputs</button>'}${live?'':'<button type="button" data-m3-run-act="recompute">Recompute</button>'}</div>`+
    (live?'':`<p class="muted" id="m3-recompute-why">${esc(heat.gone.has(r)?runGoneText(i+1):'Recompute this run to cut, probe or export CSV.')}</p>`)+(r.surface?'':`<p class="muted" id="m3-map-why">${esc(NO_MAP_TEXT)}</p>`)+
    `<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>Probe (${esc(u)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(heat.probe?.point?.[k]??'')}" inputmode="decimal" aria-label="probe ${a}"></label>`).join('')}<button type="submit">Probe</button></fieldset></form>`+
    `<p id="m3-probe-result" aria-live="polite">${esc(heat.probe?.text||'')}</p>`+
    `<p class="m3-exports">Export: ${live?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv" download>Surface (CSV)</a> · ${heat.cut&&heat.cut.run===i?`${cutLink(null,runCutName(i,heat.cut,componentOf().length_unit))} · `:''}`:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
  }
  return '';
 }
 // T1: a time-dependent run: the slider over its study times, the values there, the graphs, the probe over time
 const shownTime=i=>{const r=heat.records[i];return heat.time.has(i)?heat.time.get(i):recordTimes(r).length-1;};
 function transientRunPage(i,rec){
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),ti=shownTime(i),t=recordTimes(r);
  const same=keptRunFor(written(),heat.records)===i,st=sliderState(r,ti,{live:!!live,stale:!same});
  const per={m:1,mm:1e-3,um:1e-6,nm:1e-9}[unit]||1;
  return `<h3>Run ${i+1} · Temperature · t = ${esc(showTime(t[ti],t))}</h3>`+
   `<div class="m3-time${st.stale?' stale':''}" id="m3-time"><label for="m3-time-slider">Time</label><input type="range" id="m3-time-slider" data-m3-time min="0" max="${t.length-1}" step="1" value="${ti}" aria-valuetext="${esc(st.label)}">`+
   `<output id="m3-time-label" for="m3-time-slider">${esc(st.label)}</output><small id="m3-time-why">${esc(st.text)}</small>`+
   `<label>Colours <select id="m3-time-range" data-m3-range>${RANGES.map(([k,l])=>`<option value="${k}"${heat.range===k?' selected':''}>${l}</option>`).join('')}</select></label></div>`+
   `<table class="m3-values" id="m3-values"><tbody>${valuesRowsAt(r.values,ti,unit,per).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   `<p class="muted" id="m3-sign">Heat rates out of the model are positive (a fixed temperature that takes heat in shows a negative rate).</p>`+
   (r.values.largest_gross_heat_rate?`<p class="muted" id="m3-balance-note">${esc(BALANCE_NOTE)}</p>`:'')+   // TH10
   `<figure id="m3-graph-tmax">${lineGraph({'T max':tmaxSeries(r.values)},{title:'T max',yUnit:'K',times:t,marker:t[ti]})}</figure>`+
   `<figure id="m3-graph-rates">${lineGraph(heatRateSeries(r.values),{title:'Heat rate out, per boundary',yUnit:'W',times:t,marker:t[ti]})}</figure>`+
   `<p class="muted">Mesh: ${esc(meshText(r.mesh))}.${same?' These are the current inputs.':' The inputs have changed since this run.'}</p>`+
   `<div class="m3-actions">${same?'':'<button type="button" data-m3-run-act="inputs">Use this run\'s inputs</button>'}${live?'':'<button type="button" data-m3-run-act="recompute">Recompute</button>'}</div>`+
   (live?'':`<p class="muted" id="m3-recompute-why">Recompute this run to cut, probe or export CSV.</p>`)+
   `<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>Probe (${esc(u)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(heat.probe?.point?.[k]??'')}" inputmode="decimal" aria-label="probe ${a}"></label>`).join('')}<button type="submit">Probe at this time</button><button type="button" data-m3-probe-all>Probe over time</button></fieldset></form>`+
   `<p id="m3-probe-result" aria-live="polite">${esc(heat.probe?.text||'')}</p>`+
   (heat.probe?.series?`<figure id="m3-graph-probe">${lineGraph({'T':heat.probe.series.time.values.map((x,k)=>[x,heat.probe.series.temperature.values[k]])},{title:'T at the probe',yUnit:'K',times:t,marker:t[ti]})}</figure>`:'')+
   `<p class="m3-exports">Export: ${live?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv?time=${ti}" download>Surface at this time (CSV)</a> · ${heat.probe?.point&&heat.probe.series?`<a id="m3-probe-csv" href="/api/model3d/runs/${esc(live)}/export/probe.csv?point=${heat.probe.point.map(encodeURIComponent).join(',')}" download>Probe over time (CSV)</a> · `:''}`:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 async function setTime(i,ti){
  heat.time.set(i,ti);heat.cut=null;heat.viewer?.setCut(null);
  const live=heat.live[i],key=`${live}:${ti}`;
  if(live&&!heat.frames.has(key)){
   try{heat.frames.set(key,await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?time=${ti}`)));}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};}
  }
  ctx.render();document.getElementById('m3-time-slider')?.focus();
 }
 // the surface the result view shows: a steady record's, or a time-dependent record's at its shown time (null: not held)
 function resultSurface(i){
  const r=heat.records[i];
  if(isThermoRecord(r))return thermoDrawn(i).surface??null;
  if(r.result===JOULE_RECORD)return fieldSurface(r,heat.quantity,heat.live[i]?heat.fields.get(`${heat.live[i]}:${heat.quantity}`)||null:null);   // J1
  if(r.result===STRESS_RECORD)return stressSurface(r,heat.stressField,heat.live[i]?heat.fields.get(`${heat.live[i]}:${heat.stressField}`)||null:null);   // S1
  if(recordKind(r.result)===ELASTIC_RECORD)return structureSurface(r,heat.stressField,heat.live[i]?heat.fields.get(`${heat.live[i]}:${heat.stressField}`)||null:null);   // E1
  if(recordKind(r.result)===MODES_RECORD)return r.surface?.mode_shapes?modesSurface(r,shownMode(i),heat.modeField):null;   // M1
  if(isRotatingRecord(r)){const at=rotatingState(r);return shapesHere(r,at)?waveSurface(r,waveFieldOf(r),shownMode(i),at.phase):null;}   // the shapes of their own speed only
  if(isPrestressedRecord(r))return prestressedSurface(r,shownMode(i),heat.preField);
  if(isWaveRecord(r))return waveSurface(r,waveFieldOf(r),shownMode(i));   // W1: every menu entry is in the record
  if(isExplicitRecord(r)){const k=exShownTime(i),f=exFieldOf(r),live=heat.live[i];   // X1: a kept instant, else a held run's answer
   return explicitSurface(r,f,k,{live:live?heat.fields.get(`${live}:ex:${f}:${k}`)||null:null,scale:heat.exScale});}
  if(isNonlinearRecord(r)){const live=heat.live[i],field=nlDrawnField(i),step=shownStep(i);   // N1: the record at the last step, else a held run
   return nonlinearSurface(r,field,{step,live:live?heat.fields.get(`${live}:${field}:${step}`)||null:null,
    liveU:live?heat.fields.get(`${live}:displacement:${step}`)||null:null,scale:deformation(r).scale});}
  if(!isTransientRecord(r))return r.surface;
  const ti=shownTime(i),live=heat.live[i];
  return frameSurface(r,ti,{live:live?heat.frames.get(`${live}:${ti}`)||null:null,mode:heat.range});
 }
 // J1: Electric currents (3D), its conductivity and fixed potentials, and the Multiphysics coupling
 function jouleSettings(){
  const h=heatOf(doc),labels=terminalLabels(doc);
  if(selection==='elec')return `<h3>Electric currents (3D)</h3><p class="muted">Steady DC conduction (joule.steady3d with Heat transfer (3D)). Every outer face without a fixed potential is electrically insulating. A fixed potential of 0 V is a ground.</p>`+
   (check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:'')+
   `<form class="m3-heat-add" data-m3-add-potential><label>Fixed potential on <input name="name" value="z1" spellcheck="false" aria-label="boundary name"></label><label>at <input name="value" value="1 V" spellcheck="false"></label><button type="submit">Add fixed potential</button></form>`+
   `<form class="m3-heat-add" data-m3-add-ground><label>Ground on <input name="name" value="z0" spellcheck="false" aria-label="ground boundary name"></label><button type="submit">Add ground</button></form>`+
   `<div class="m3-actions"><button type="button" data-m3-electric="remove">Remove Electric currents</button></div>`;
  if(selection==='elec:sigma')return `<h3>Electrical conductivity</h3><p class="muted">Each region's electrical conductivity comes from its material (S/m, constant); an insulator needs a small positive value.</p>`+
   Object.entries(doc.materials||{}).map(([n,p])=>heatField('sigma',n,`${n}, σ`,p.electrical_conductivity??'')).join('');
  const m=/^elec:fixed:(.+)$/.exec(selection);
  if(m&&h?.prescribed_electric_potential?.[m[1]]!==undefined)return `<h3>${esc(labels[m[1]])}</h3><p>On <code>${esc(m[1])}</code>.</p>`+
   heatField('pot',m[1],'Potential',h.prescribed_electric_potential[m[1]])+`<div class="m3-actions"><button type="button" data-m3-unpot="${esc(m[1])}">Delete</button></div>`;
  if(selection==='elec:insulating')return `<h3>Insulating</h3><p>Every outer face that no fixed potential names is electrically insulating (no current crosses it).</p>`;
  if(selection==='mph'||selection==='mph:heating')return `<h3>Electromagnetic heating</h3><p>Electric currents → Heat transfer: each tetrahedron is heated by J·E, constant in it (a one-way coupling).</p>`;
  return '';
 }
 function jouleRunPage(i,rec){
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i;
  const q=quantityOf(heat.quantity);
  return `<h3>Run ${i+1} · ${esc(q.label)}</h3>`+
   `<label class="m3-field">Quantity <select id="m3-quantity" data-m3-quantity>${quantitiesOf(r).map(x=>`<option value="${x.field}"${x.field===heat.quantity?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (heat.quantity==='joule_power_density'&&!live?`<p class="muted" id="m3-field-why">${esc(NO_JOULE_MAP)}</p>`:'')+
   `<table class="m3-values" id="m3-values"><tbody>${[...jouleValueRows(r.values,plainly(r.document)),...valuesRows(withExtremes(r.values,live&&heat.liveValues?.get(live)),unit,{})].map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   `<p class="muted" id="m3-sign">Currents are positive into the model. ${esc(HEAT_RATE_SIGN)}</p>`+
   `<p class="muted">Mesh: ${esc(meshText(r.mesh))}.${same?' These are the current inputs.':' The inputs have changed since this run.'}</p>`+
   `<div class="m3-actions">${same?'':'<button type="button" data-m3-run-act="inputs">Use this run\'s inputs</button>'}${live?'':'<button type="button" data-m3-run-act="recompute">Recompute</button>'}</div>`+
   (live?'':`<p class="muted" id="m3-recompute-why">Recompute this run to cut, probe or export CSV.</p>`)+
   `<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>Probe (${esc(u)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(heat.probe?.point?.[k]??'')}" inputmode="decimal" aria-label="probe ${a}"></label>`).join('')}<button type="submit">Probe</button></fieldset></form>`+
   `<p id="m3-probe-result" aria-live="polite">${esc(heat.probe?.text||'')}</p>`+
   `<p class="m3-exports">Export: ${live?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv${heat.quantity==='temperature'?'':`?field=${heat.quantity}`}" download>Surface ${esc(q.label)} (CSV)</a> · `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 // E1, M1: Structure or Natural frequencies (3D): supports, loads or the mode count, the elastic material
 function solidSettings(){
  const e=solidOf(doc),labels=supportLabels(doc),loads=loadLabels(doc),modes=e.type!==ELASTIC;
  const refusedLine=check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:/^Supports leave /.test(failureHere()?.message??'')?`<p class="m3-refused">${esc(failureHere().message)}</p>`:'';
  if(selection==='solid')return `<h3>${esc(modes?SW.modes:SW.structure)}</h3>`+
   `<p class="muted">${modes?`The lowest natural frequencies and mode shapes of the supported component (${esc(MODES_RECORD.replace(/-run-v1$/,''))}); no loads, no heat.`:'Linear elasticity of the component under its supports and loads (mechanics.elasticity3d); no heat. Every outer face without a support or a load is free.'}</p>`+refusedLine+
   `<form class="m3-heat-add" data-m3-add-solid-support><label>Support on <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>as <select name="kind" aria-label="support kind"><option value="fixed">Fixed (all directions)</option><option value="roller">Roller (normal only)</option></select></label><button type="submit">Add support</button></form>`+
   (modes?'':`<form class="m3-heat-add" data-m3-add-traction><label>Traction on <input name="name" value="z1" spellcheck="false" aria-label="traction boundary name"></label>`+
    ['x','y','z'].map(a=>`<label>${a} <input name="${a}" value="0 MPa" spellcheck="false" aria-label="traction ${a}"></label>`).join('')+`<button type="submit">Add traction</button></form>`+
    `<form class="m3-heat-add" data-m3-add-pressure><label>Gauge pressure on <input name="name" value="z1" spellcheck="false" aria-label="pressure boundary name"></label><label>of <input name="value" value="1 MPa" spellcheck="false" aria-label="gauge pressure"></label><button type="submit">Add pressure</button></form>`+
    `<form class="m3-heat-add" data-m3-body><fieldset><legend>${esc(SW.body_force)} (N/m³)</legend>`+['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(componentsOf(e.body_force_density)[k]??'0 N/m^3')}" spellcheck="false" aria-label="body force ${a}"></label>`).join('')+
    `<button type="submit">Set body force</button>${e.body_force_density?'<button type="button" data-m3-unbody>Remove body force</button>':''}</fieldset></form>`)+
   (modes?`<p class="muted">${esc(SW.no_loads)}</p>`:'')+
   `<p class="muted">A roller takes one plane face normal to x, y or z. Fix one face, or add rollers on three faces normal to x, y and z.</p>`+
   `<div class="m3-actions">${modes?`<button type="button" data-m3-solid="structure">Switch to ${esc(SW.structure)}</button>`:`<button type="button" data-m3-solid="modes">Switch to ${esc(SW.modes)}</button>`}<button type="button" data-m3-solid="remove">Remove ${esc(modes?SW.modes:SW.structure)}</button></div>`;
  if(selection==='solid:material')return `<h3>${esc(modes?SW.modes_material:SW.elastic_material)}</h3><p class="muted">Each region's Young's modulus (Pa) and Poisson ratio (−1 < ν < 0.5)${modes?' and mass density (kg/m³)':''} come from its material, constant.</p>`+directionRefusal()+
   Object.entries(doc.materials||{}).map(([n,p])=>(!p.orthotropic?heatField('E',n,`${n}, E`,p.youngs_modulus??'')+heatField('nu',n,`${n}, ν`,p.poisson_ratio??'')+(modes?heatField('rho',n,`${n}, ρ`,p.mass_density??''):''):'')+recordInputs(n)).join('')+axesInputs();
  if(selection==='solid:modes')return `<h3>${esc(SW.mode_count)}</h3><p class="muted">The number of lowest natural frequencies searched, 1 to ${MAXIMUM_MODES}.</p>`+refusedLine+heatField('modes','count',SW.mode_count,String(e.mode_count??''));
  let m=/^solid:support:(.+)$/.exec(selection);
  if(m&&e.supports?.[m[1]]!==undefined){const kind=e.supports[m[1]],axis=rollerAxis(m[1]);
   return `<h3>${esc(labels[m[1]])}</h3><p>On <code>${esc(m[1])}</code>: ${kind==='fixed'?'u = 0 in all directions.':`the normal component${axis?` (u_${axis})`:''} is 0; the face is free to slide.`}</p>`+
    `<div class="m3-actions"><button type="button" data-m3-solid-unsupport="${esc(m[1])}">Delete</button></div>`;}
  m=/^solid:held:(.+)$/.exec(selection);
  if(m&&heldComponents(doc)[m[1]]!==undefined)return `<h3>${esc(SW.held)}</h3><p>On <code>${esc(m[1])}</code>: ${esc(heldComponents(doc)[m[1]])} held at 0 (prescribed_displacement of the document). Studio keeps it and does not edit it.</p>`;
  m=/^solid:(traction|gauge_pressure):(.+)$/.exec(selection);
  if(m&&e[m[1]]?.[m[2]]!==undefined){const v=e[m[1]][m[2]];
   return `<h3>${esc(loads[`${m[1]}:${m[2]}`])}</h3><p>On <code>${esc(m[2])}</code>: ${esc(m[1]==='traction'?`(${componentsOf(v).join(', ')})`:v)}${m[1]==='gauge_pressure'?' (positive pushes into the body)':''}.</p>`+
    `<div class="m3-actions"><button type="button" data-m3-unload="${esc(m[1])}" data-m3-unload-name="${esc(m[2])}">Delete</button></div>`;}
  if(selection==='solid:body')return `<h3>${esc(SW.body_force)}</h3><p>(${esc(componentsOf(e.body_force_density).join(', '))}) in every region.</p>`;
  if(selection==='solid:free')return `<h3>${esc(SW.free)}</h3><p>Every outer face that no support${modes?'':' or load'} names is free.</p>`;
  return '';
 }
 const shownMode=i=>heat.mode.get(i)??(isMoistureRecord(heat.records[i])?lastEntry(heat.records[i]):1);
 // N1: the load step shown per run (the last when none was chosen) and the quantity of a nonlinear record
 const shownStep=i=>heat.step.get(i)??lastStep(heat.records[i]);
 const nlFieldOf=r=>heat.nlField.get(r.result)??nlQuantitiesOf(r)[0].field;
 // the field drawn for run i at its shown step: the chosen one, or |u| where the engine keeps the chosen one at the end only
 const nlDrawnField=i=>{const r=heat.records[i],f=nlFieldOf(r);return fieldAtStep(r,f,shownStep(i))?f:'displacement_magnitude';};
 // N1: Contact, Plasticity or Large deformation (3D): supports, prescribed displacements, the kind's keys, the material
 function nonlinearSettings(){
  const e=nonlinearOf(doc),labels=supportLabels(doc),finite=e.type===FINITE,plastic=e.type===PLASTIC||finite,contact=e.type===CONTACT,hyper=e.type===HYPER;
  const refusedLine=check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:failureHere()?`<p class="m3-refused">${esc(failureHere().message)}</p>`:'';
  const what=contact?'Small-strain frictionless contact between the bodies of the component, or of a body and a rigid plane (mechanics.contact3d), at the given loads.':
   finite?'Finite-strain J2 plasticity along the load factors (mechanics.finite_strain_plasticity3d): F = Fe Fp, logarithmic elastic strain, isotropic hardening; each converged load factor is a step. Ten-node tetrahedra with the mean dilatation unless set otherwise.':
   plastic?`Small-strain ${({chaboche:'Chaboche',drucker_prager:'Drucker–Prager'})[plasticModelOf(e)]??'J2'} plasticity along the ${e.load_cases?'load cases':'load factors'} (mechanics.plasticity3d); each converged load factor is a step.`:
   'Static large deformation of a compressible Neo-Hookean body under dead loads, in load steps (mechanics.hyperelasticity3d).';
  // another plastic model or load cases: shown, not edited (the run refuses them by name)
  if(e.type===PLASTIC&&(plasticModelOf(e)!=='j2'||e.load_cases)&&!/^solid:support:/.test(selection))return `<h3>${esc(nlKindName(e.type))}</h3><p class="muted">${esc(what)}</p><p class="muted" id="m3-nl-no-form">${esc(NW.no_form)}</p>`+refusedLine;
  if(selection==='solid')return `<h3>${esc(nlKindName(e.type))}</h3><p class="muted">${esc(what)} No heat. Every outer face without a support or a load is free.</p>`+refusedLine+
   `<form class="m3-heat-add" data-m3-nl-support><label>Support on <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>as <select name="kind" aria-label="support kind"><option value="fixed">Fixed (all directions)</option><option value="roller">Roller (normal only)</option></select></label><button type="submit">Add support</button></form>`+
   `<form class="m3-heat-add" data-m3-nl-prescribed><label>${esc(NW.prescribed)} on <input name="name" value="x1" spellcheck="false" aria-label="prescribed displacement boundary name"></label>`+
   ['x','y','z'].map(a=>`<label>${a} <input name="${a}" value="" placeholder="free" spellcheck="false" aria-label="prescribed displacement ${a}"></label>`).join('')+`<button type="submit">Add</button></form>`+
   (contact?`<form class="m3-heat-add" data-m3-nl-pair><label>${esc(NW.pair)} <input name="pair" value="pair${Object.keys(e.contact||{}).length+1}" spellcheck="false" aria-label="contact pair name"></label>`+
    `<label>${esc(NW.slave)} <input name="slave" value="z1" spellcheck="false" aria-label="slave boundary name"></label><label>${esc(NW.master)} <input name="master" value="" spellcheck="false" aria-label="master boundary name" placeholder="a boundary of another body"></label>`+
    `<label>μ <input name="friction" value="" placeholder="the entry's" spellcheck="false" aria-label="pair friction coefficient"></label><button type="submit">Add pair</button></form>`+
    `<form class="m3-heat-add" data-m3-nl-plane><label>${esc(NW.pair)} <input name="pair" value="plane" spellcheck="false" aria-label="rigid plane pair name"></label><label>${esc(NW.slave)} <input name="slave" value="z1" spellcheck="false" aria-label="rigid plane slave boundary name"></label>`+
    `<fieldset><legend>${esc(NW.rigid_plane)}</legend>`+['x','y','z'].map(a=>`<label>point ${a} <input name="p${a}" value="0 mm" spellcheck="false" aria-label="plane point ${a}"></label>`).join('')+
    ['x','y','z'].map((a,k)=>`<label>normal ${a} <input name="n${a}" value="${k===2?'-1':'0'}" spellcheck="false" aria-label="plane normal ${a}"></label>`).join('')+
    ['x','y','z'].map(a=>`<label>move ${a} <input name="d${a}" value="0 mm" spellcheck="false" aria-label="plane displacement ${a}"></label>`).join('')+`</fieldset><button type="submit">Add rigid plane</button></form>`:'')+
   (contact?heatField('mu','entry',`${NW.friction} (μ, every pair; empty: ${NW.frictionless})`,e.friction_coefficient??'')+
    (isFrictional(e)?heatField('lf','path',NW.load_factors,(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).join(', ')):''):'')+   // F1
   (hyper?nlModelFields(e):'')+   // F1
   (plastic?heatField('lf','path',NW.load_factors,(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).join(', ')):'')+
   (hyper?heatField('ls','steps',NW.load_steps,String(e.load_steps??''))+heatField('lf','path',`${NW.load_factors} (in place of the steps)`,(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).join(', ')):'')+
   (finite?finiteFields(e)+`<p class="muted" id="m3-nl-traction">${esc(NW.traction_nominal)}</p>`:'')+
   `<p class="muted">A roller takes one plane face normal to x, y or z. Fix one face, or add rollers on three faces normal to x, y and z.</p>`+
   `<div class="m3-actions"><button type="button" data-m3-nl="remove">Remove ${esc(nlKindName(e.type))}</button></div>`;
  if(selection==='solid:material')return `<h3>${esc(plastic?NW.plastic_material:NW.elastic_material)}</h3><p class="muted">Each region's Young's modulus (Pa) and Poisson ratio (−1 < ν < 0.5)${plastic?`, yield stress and hardening moduli (Pa; ${esc(NW.hardening_zero)})`:''} come from its material, constant.</p>`+
   Object.entries(doc.materials||{}).map(([n,p])=>heatField('E',n,`${n}, E`,p.youngs_modulus??'')+heatField('nu',n,`${n}, ν`,p.poisson_ratio??'')+
    (plastic?heatField('sy',n,`${n}, ${NW.yield_stress}`,p.yield_stress??'')+heatField('hiso',n,`${n}, ${NW.isotropic}`,p.isotropic_hardening_modulus??'')+
     (finite?'':heatField('hkin',n,`${n}, ${NW.kinematic}`,p.kinematic_hardening_modulus??'')):'')).join('');
  if(selection==='nl:path')return `<h3>${esc(e.load_factors!==undefined?NW.load_factors:NW.load_steps)}</h3>`+refusedLine+
   (plastic?heatField('lf','path',NW.load_factors,(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).join(', ')):heatField('ls','steps',NW.load_steps,String(e.load_steps??'')));
  let m=/^solid:support:(.+)$/.exec(selection);
  if(m&&e.supports?.[m[1]]!==undefined)return `<h3>${esc(labels[m[1]])}</h3><p>On <code>${esc(m[1])}</code>: ${e.supports[m[1]]==='fixed'?'u = 0 in all directions.':'the normal component is 0; the face is free to slide.'}</p>`+
   `<div class="m3-actions"><button type="button" data-m3-nl-unsupport="${esc(m[1])}">Delete</button></div>`;
  m=/^nl:prescribed:(.+)$/.exec(selection);
  if(m&&e.prescribed_displacement?.[m[1]])return `<h3>${esc(NW.prescribed)}</h3><p>On <code>${esc(m[1])}</code>: ${esc(Object.entries(e.prescribed_displacement[m[1]]).map(([a,v])=>`u_${a} = ${v}`).join(', '))} at load factor 1.</p>`+
   `<div class="m3-actions"><button type="button" data-m3-nl-unprescribe="${esc(m[1])}">Delete</button></div>`;
  if(selection==='nl:friction')return `<h3>${esc(NW.friction)}</h3><p class="muted">Coulomb friction between every pair, unless a pair gives its own. With a coefficient the contact follows its load factors ([1] when none are given); each step is a converged load factor.</p>`+refusedLine+
   heatField('mu','entry',NW.friction,e.friction_coefficient??'')+(isFrictional(e)?heatField('lf','path',NW.load_factors,(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).join(', ')):'');   // F1
  if(selection==='nl:model')return `<h3>${esc(NW.model)}</h3>`+refusedLine+nlModelFields(e);   // F1
  if(['nl:order','nl:md','nl:curved','nl:accept'].includes(selection))return `<h3>${esc(nlKindName(e.type))}</h3>`+refusedLine+finiteFields(e);
  m=/^nl:pair:(.+)$/.exec(selection);
  if(m&&e.contact?.[m[1]]){const p=e.contact[m[1]];
   return `<h3>${esc(NW.pair)} ${esc(m[1])}</h3>`+heatField('mu',`pair:${m[1]}`,`${NW.pair_friction} (empty: the entry's)`,p.friction_coefficient??'')+`<p>${esc(NW.slave)} <code>${esc(p.slave)}</code> against ${p.master?`${esc(NW.master)} <code>${esc(p.master)}</code>`:esc(p.rigid_plane?NW.rigid_plane:'a rigid sphere')}.</p>`+
    `<div class="m3-actions"><button type="button" data-m3-nl-unpair="${esc(m[1])}">Delete</button></div>`;}
  return refusedLine;
 }
 // Large-strain plasticity: the element order, the mean dilatation, curved cavity faces and the acknowledgement
 function finiteFields(e){
  const kept=heat.records[keptRunFor(written(),heat.records)],w=(kept?.values?.warnings||[]).find(x=>['W-P1-LOCKING','W-MEAN-DILATATION-SOFT'].includes(x.code));
  return heatField('nlo','order',`${NW.element_order} (1 or 2; empty: ${NW.order_default})`,e.element_order??'')+
   heatField('nlmd','md',`${NW.mean_dilatation} (true or false; empty: true)`,e.mean_dilatation??'')+
   (hasCavity(doc)||e.curved_faces!==undefined?heatField('nlcf','curved',`${NW.curved_faces} (true or false; empty: ${NW.curved_default})`,e.curved_faces??''):'')+
   ((e.element_order??2)===1?heatField('nlacc','accept',`${NW.accept} (W-P1-LOCKING; empty: not acknowledged)`,e.accept?.['W-P1-LOCKING']??''):'')+
   (w?`<p class="m3-warning" id="m3-nl-locking" role="note">${esc(NW.warning)} ${esc(w.code)}: ${esc(w.message)}${w.acknowledged?` (${esc(NW.accepted)}: ${esc(w.acknowledged)})`:''}</p>`:'')+
   finiteSize(e);
 }
 // the size of a run before it starts: the load factors and the mesh estimate's tetrahedra (the nodes, and so the
 // unknowns, 3 × nodes, are known once the mesh is made)
 function finiteSize(e){
  const factors=(Array.isArray(e.load_factors)?e.load_factors:e.load_factors?.values??[]).length,tets=check?.mesh?.ok?check.mesh.estimate?.tetrahedra:null;
  return `<p class="muted" id="m3-nl-size">${esc(NW.factors)}: ${factors}${tets?` · about ${Number(tets).toLocaleString('en-US')} tetrahedra (estimate) at element order ${e.element_order??2}`:''}; ${esc(NW.unknowns)}: 3 × the nodes, given with the run.</p>`;
 }
 // F1: the material model of Large deformation: the choice and its parameters
 function nlModelFields(e){
  const type=e.model?.type??'neo_hookean';
  return `<label class="m3-field">${esc(NW.model)} <select id="m3-nl-model" data-m3-nl-model>${MODEL_TYPES.map(t=>`<option value="${t}"${t===type?' selected':''}>${esc(NW[t])}</option>`).join('')}</select></label>`+
   (type==='mooney_rivlin'?heatField('c01','model',NW.c01_fraction,e.model.c01_fraction??''):'')+
   (type==='ogden'?heatField('ogden','model',NW.ogden_terms,(e.model.terms||[]).map(t=>`${t.weight}:${t.exponent}`).join(', ')):'')+
   `<p class="muted" id="m3-nl-model-words">${esc(modelWords(e.model))}</p>`;
 }
 // W1: Driven guide, Induction heating, Acoustic pressure or Acoustic modes (3D): the kind's keys, conditions and materials
 const waveFieldOf=r=>heat.waveField.get(r.result)??waveQuantitiesOf(r)[0]?.field;
 // a convection field edits one of its two values: the key is "<boundary>:<which>"
 function convectionPair(key,raw){
  const e=waveOf(doc),[b,which]=[key.slice(0,key.lastIndexOf(':')),key.slice(key.lastIndexOf(':')+1)],c=e?.convection?.[b]||{};
  return which==='h'?[raw,c.ambient_temperature??'']:[c.heat_transfer_coefficient??'',raw];
 }
 // R12: a narrow duct's field edits its size or temperature: the key is "<region>:size" or "<region>:ambient_temperature"
 function narrowValues(key,raw){
  const [r,which]=[key.slice(0,key.lastIndexOf(':')),key.slice(key.lastIndexOf(':')+1)],d=waveOf(doc)?.narrow_ducts?.[r]||{};
  return {cross_section:d.cross_section,size:which==='size'?raw:(d.radius??d.gap),ambient_temperature:which==='size'?d.ambient_temperature:raw};
 }
 const TOPOLOGY_WORDS=Object.freeze({volume_fraction:VW.volume_fraction,filter_radius:VW.filter_radius,penalization_exponent:`${VW.penalization} (≥ 1, default 3)`,
  minimum_stiffness_ratio:`${VW.minimum_stiffness} (default 1e-9)`,move_limit:`${VW.move_limit} (default 0.2)`,relative_tolerance:`${VW.relative_tolerance} (default 0.01)`,
  iteration_limit:`${VW.iteration_limit} (0 to 1000, default 200)`});
 // M2: a Fröhlich field edits one of its two values: the key is "<material>:mu" or "<material>:bs"
 function bhPair(key,raw){
  const [n,which]=[key.slice(0,key.lastIndexOf(':')),key.slice(key.lastIndexOf(':')+1)],bh=doc.materials?.[n]?.bh_model||{};
  return which==='mu'?{initial_relative_permeability:raw,saturation_flux_density:bh.saturation_flux_density??''}:
   {initial_relative_permeability:bh.initial_relative_permeability??'',saturation_flux_density:raw};
 }
 const WAVE_WHAT=Object.freeze({[DRIVEN]:'A driven time-harmonic electric field in a guide with rectangular TE10 ports (em.driven3d): the ports\' scattering matrix and the field driven at each port. Every outer face that is not a port or absorbing is a perfect electric conductor, and so is a feature without a material.',
  [INDUCTION]:'Steady induction heating (em.induction_heating3d): stranded solenoid coils drive eddy currents whose time-averaged loss heats the same mesh, one way. Every outer face without a thermal condition is insulated.',
  [PRESSURE]:'The acoustic pressure of a fluid at each frequency (acoustics.pressure3d), from a velocity or a pressure on its faces. Every outer face without a condition is rigid.',
  [AMODES]:'The lowest natural frequencies and pressure shapes of a fluid cavity (acoustics.modes3d). Every outer face without a zero pressure is rigid.',
  [MAGNETOSTATICS]:'The static magnetic field of DC port currents (em.magnetostatics3d): solenoid coils and solid conductors, linear, permanent-magnet or B-H materials; the flux linkage, the energy and, for a linear document, the inductance matrix. A conductor\'s terminals lie on flux walls.',
  [EDDY]:'The time-harmonic magnetic field at one frequency (em.eddy_current3d): the induced current, the Joule loss and the port impedance Z = R − iωL. A conductor\'s terminals lie on flux walls.',
  [PIEZO_MODES]:'The resonances (terminal shorted) and antiresonances (terminal open) of a piezoelectric body (piezoelectric.modes3d), paired, with each pair\'s coupling k². The tensors are kept as the file writes them.',
  [PIEZO_HARMONIC]:'The steady response of a piezoelectric body to electrode voltages at each frequency (piezoelectric.harmonic3d), and the admittance Y = I / V of a single driven electrode. The tensors are kept as the file writes them.',
  [CONJUGATE]:'Steady conjugate heat transfer (thermal.conjugate3d): the document\'s flow block is solved first (laminar Stokes or Navier–Stokes in the fluid regions), and its velocity carries heat through the fluid while the solids conduct, one way, with constant properties and no buoyancy. Every outer face without a heat condition is insulated; every fluid face without a prescribed velocity or a traction is a no-slip wall.',   // C1
  [MOVING]:'Conductors moving at steady state through a static magnetic field (em.moving_conductor3d): translating or rotating regions under DC coils or a uniform applied field, the sources at rest, J = σ(E + v × B). Each moving body\'s Lorentz force J × B (not the total force when μr ≠ 1), its torque and its loss. Every outer face that is not a flux wall is natural (n × H = 0).',
  [TOPOLOGY]:'Where to put material so that the solid is as stiff as possible for its loads with a given volume (mechanics.topology3d): SIMP, a density filter of fixed radius and the optimality-criteria update on every tetrahedron. Every outer face without a support or a traction is free; one solid material (E and ν from Materials).',
  [STOKES3D]:'Steady creeping flow (flow.stokes3d): P2 velocity and P1 pressure (Taylor–Hood) on the tetrahedra, from a velocity (a wall is 0, 0, 0) or a traction on each named boundary and a body force. Every outer face without a condition is stress free, so fluid may cross it. Studio solves at most 10,000 tetrahedra (after the corner split) and shows an estimate before the solve; a larger mesh runs with Python or the command line.',
  [NAVIER_STOKES3D]:'Steady incompressible flow with convection (flow.navier_stokes3d): Newton steps from the Stokes field, on the same P2-P1 tetrahedra and conditions; each fluid also needs its mass density. Every outer face without a condition is stress free. Studio solves at most 10,000 tetrahedra (after the corner split) and shows an estimate before the solve; a larger mesh runs with Python or the command line.'});
// Natural frequencies under load: its pages (workspace-model3d-prestressed.mjs), with the refusal at its value
 function prestressedSettings(){
  const failure=failureHere(),off=check?.run?.ok===false?check.run:null;
  return prestressedPage(doc,selection,{field:heatField,esc,refused:off?.refused??failure?.message??'',path:off?off.path:failure?.path,notes:warningLines(check?.run?.warnings)});
 }
 // the moisture kinds' pages (workspace-model3d-moisture-edit.mjs)
 function moistureSettings(node,refusedLine=''){
  return moisturePage(doc,node,{field:(key,label,value)=>heatField('mo',key,label,value),esc,words:OW,what:moistureWhat(moistureOf(doc).type),refused:refusedLine,warnings:warningLines(check?.run?.warnings),record:recordInputs,axes:axesInputs});
 }
 // a spinning component: its values as fields; the static loads as the file has them
 const rotatingState=r=>{if(!heat.rotating.has(r))heat.rotating.set(r,rotatingOpenState(r));return heat.rotating.get(r);};
 function rotatingSettings(refusedLine){
  const e=rotatingOf(doc),language=chosenLanguage(),T=ROTATING_STRINGS[language],kept=ROTATING_KEPT.filter(k=>e[k]!==undefined);
  const field=([key,label,value,hint])=>heatField('rk',key,label+(hint?` (${hint})`:''),value);
  if(selection==='wave:material')return `<div translate="no" lang="${language}"><h3>${esc(T.materials)}</h3>${refusedLine}`+Object.entries(doc.materials||{}).map(([n,p])=>heatField('E',n,`${n}, E`,p.youngs_modulus??'')+heatField('nu',n,`${n}, ν`,p.poisson_ratio??'')+heatField('rho',n,`${n}, ρ`,p.mass_density??'')).join('')+`</div>`;
  return `<div translate="no" lang="${language}" id="rk-settings"><h3>${esc(T.kind)}</h3><p class="muted">${esc(T.what)}</p>${refusedLine}`+rotatingFields(e,language).map(field).join('')+
   `<label class="m3-field">${esc(T.static_form)} <select id="rk-static" data-rk-static>${['small','large'].map(v=>`<option value="${v}"${(e.static_deformation??'small')===v?' selected':''}>${esc(T[v])}</option>`).join('')}</select><small>${esc(T.form_hint)}</small></label>`+
   `<label class="m3-field"><span><input type="checkbox" id="rk-axisymmetric" data-rk-axisymmetric${e.axisymmetric_rotor?' checked':''}> ${esc(T.axisymmetric)}</span><small>${esc(T.axisymmetric_hint)}</small></label>`+
   `<ul class="rk-supports">${Object.entries(e.supports||{}).map(([b,k])=>`<li>${esc(T.support)} <code>${esc(b)}</code>: ${esc(T[k]??k)} <button type="button" data-rk-unsupport="${esc(b)}">${esc(T.remove)} ${esc(b)}</button></li>`).join('')}${heldRows(e.prescribed_displacement).map(([b,c])=>`<li>${esc(T.component_support)} <code>${esc(b)}</code>: ${esc(c)}</li>`).join('')}</ul>`+
   `<form class="m3-heat-add" data-rk-support><label>${esc(T.on)} <input name="name" value="z0" spellcheck="false"></label><label>${esc(T.as)} <select name="kind"><option value="fixed">${esc(T.fixed)}</option><option value="roller">${esc(T.roller)}</option></select></label><button type="submit">${esc(T.add_support)}</button></form>`+
   (kept.length?`<p class="muted" id="rk-kept">${kept.map(k=>`<code>${k}</code>`).join(', ')}: ${esc(T.read_only)}</p>`:'')+`</div>`;
 }
 function waveSettings(){
  const e=waveOf(doc),t=e.type,refusedLine=check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:failureHere()?`<p class="m3-refused">${esc(failureHere().message)}</p>`:'';
  if(moistureOf(doc))return moistureSettings(selection,refusedLine);
  if(isCellKind(t))return cellPage(doc,e,selection,{esc,refused:refusedLine});
  if(isRotating(t))return rotatingSettings(refusedLine);
  const list=v=>(v||[]).join(', ');
  const freq=()=>heatField('wf','frequency',t===PRESSURE||t===PIEZO_HARMONIC?`${VW.frequencies} (Hz, kHz, MHz or GHz; a list for several)`:VW.frequency,
   typeof e.frequency==='object'&&e.frequency?`${(e.frequency.values||[]).join(', ')} ${e.frequency.unit??''}`.trim():String(e.frequency??''));
  const condForm=(keys)=>`<form class="m3-heat-add" data-m3-wave-bc><label>Condition <select name="key" aria-label="condition">${keys.map(([k,l])=>`<option value="${k}">${esc(l)}</option>`).join('')}</select></label>`+
   `<label>on <input name="name" value="z0" spellcheck="false" aria-label="condition boundary name"></label><label>of <input name="value" value="" spellcheck="false" aria-label="condition value"></label><button type="submit">Add condition</button></form>`;
  const coilForm=e=>`<form class="m3-heat-add" data-m3-wave-coil><fieldset><legend>${esc(VW.coil)}</legend><label>Name <input name="name" value="coil${Object.keys(e.coils||{}).length+1}" spellcheck="false" aria-label="coil name"></label>`+
   [['center',VW.centre,'0 mm, 0 mm'],['inner_radius',VW.inner_radius,'1 mm'],['outer_radius',VW.outer_radius,'2 mm'],['zmin',VW.zmin,'0 mm'],['zmax',VW.zmax,'1 mm'],['turns',VW.turns,'10'],['current',VW.current,'1 A']]
    .map(([k,l,v])=>`<label>${esc(l)} <input name="${k}" value="${esc(v)}" spellcheck="false" aria-label="coil ${esc(l)}"></label>`).join('')+`<button type="submit">Add coil</button></fieldset></form>`;
  // M2: a solid conductor, a support and an electrode voltage are added by a form, then edited on their own rows
  const conductorForm=e=>`<form class="m3-heat-add" data-m3-wave-conductor><fieldset><legend>${esc(VW.conductor)}</legend><label>Name <input name="name" value="conductor${Object.keys(e.conductors||{}).length+1}" spellcheck="false" aria-label="conductor name"></label>`+
   [['region',VW.region,''],['terminals',VW.terminals,''],['current',VW.current,'1 A']]
    .map(([k,l,v])=>`<label>${esc(l)} <input name="${k}" value="${esc(v)}" spellcheck="false" aria-label="conductor ${esc(l)}"></label>`).join('')+`<button type="submit">Add conductor</button></fieldset></form>`;
  const supportForm=(kinds=['fixed','roller'])=>`<form class="m3-heat-add" data-m3-wave-support><label>${esc(VW.support)} on <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>as <select name="kind" aria-label="support kind">${kinds.map(k=>`<option value="${k}">${esc(VW[k])}</option>`).join('')}</select></label><button type="submit">Add support</button></form>`;
  // R12: a narrow duct of a region (Acoustic pressure), a traction on a boundary (Topology optimization)
  const narrowForm=()=>`<form class="m3-heat-add" data-m3-wave-narrow><fieldset><legend>${esc(VW.narrow_duct)}</legend><label>Region <input name="region" value="" spellcheck="false" aria-label="narrow duct region"></label>`+
   `<label>${esc(VW.cross_section)} <select name="cross_section" aria-label="narrow duct cross-section"><option value="slit">${esc(VW.slit)}</option><option value="circle">${esc(VW.circle)}</option></select></label>`+
   `<label>${esc(VW.duct_radius)} / ${esc(VW.duct_gap)} <input name="size" value="20 um" spellcheck="false" aria-label="narrow duct size"></label>`+
   `<label>${esc(VW.ambient_temperature)} <input name="ambient" value="293.15 K" spellcheck="false" aria-label="narrow duct ambient temperature"></label><button type="submit">Add narrow duct</button></fieldset></form>`;
  const tractionForm=(name='x1',value='0 MPa, -1 MPa, 0 MPa')=>`<form class="m3-heat-add" data-m3-wave-traction><label>${esc(VW.traction)} on <input name="name" value="${esc(name)}" spellcheck="false" aria-label="traction boundary name"></label>`+
   `<label>of <input name="value" value="${esc(value)}" spellcheck="false" aria-label="traction x, y, z"></label><button type="submit">Add traction</button></form>`;
  // 3D flow: a velocity on a boundary (a wall is 0, 0, 0), added in the document's order
  const velocityForm=()=>`<form class="m3-heat-add" data-m3-wave-velocity><label>${esc(VW.prescribed_velocity)} on <input name="name" value="z0" spellcheck="false" aria-label="velocity boundary name"></label>`+
   `<label>of <input name="value" value="0 m/s, 0 m/s, 1 mm/s" spellcheck="false" aria-label="velocity x, y, z"></label><button type="submit">Add velocity</button></form>`;
  const flowType=()=>`<label class="m3-field">${esc(VW.flow_type)} <select data-m3-flow-type aria-label="flow type">${[STOKES3D,NAVIER_STOKES3D].map(k=>`<option value="${k}"${k===t?' selected':''}>${esc(waveKindName(k))}</option>`).join('')}</select></label>`;
  const potentialForm=()=>`<form class="m3-heat-add" data-m3-wave-potential><label>${esc(VW.electric_potential)} on <input name="name" value="z1" spellcheck="false" aria-label="electrode boundary name"></label>`+
   `<label>of <input name="value" value="1 V" spellcheck="false" aria-label="electrode voltage"></label><button type="submit">Add voltage</button></form>`;
  if(t===CONJUGATE||t===MOVING){   // C1, moving conductors: shown as the file writes it; the page edits none of its keys
   const row=waveRows(doc,check).find(x=>x.key===selection);
   return `<h3>${esc(row&&selection!=='wave'?row.label:waveKindName(t))}</h3><p class="muted">${esc(WAVE_WHAT[t])}</p>`+refusedLine+
    (row&&selection!=='wave'?`<p>${esc(row.note)}</p>`:'')+`<p class="muted">${esc(t===MOVING?VW.moving_file:VW.conjugate_file)}</p>`+
    `<div class="m3-actions"><button type="button" data-m3-wave="remove">Remove ${esc(waveKindName(t))}</button></div>`;
  }
  if(selection==='wave'){
   let body='';
   if(t===DRIVEN)body=freq()+heatField('wp','ports',`${VW.ports} (in order)`,list(e.ports))+heatField('wa','absorbing',VW.absorbing,list(e.absorbing))+heatField('wpml','pml',`${VW.matched_layer} (${VW.matched_layer_hint})`,matchedLayerText(e))+heatField('wo','order',`${VW.element_order} (1 or 2)`,String(e.element_order??''));
   else if(t===INDUCTION)body=freq()+coilForm(e)+
    heatField('wfw','walls',VW.flux_walls,list(e.flux_walls))+condForm([['prescribed_temperature',VW.fixed_temperature],['inward_heat_flux',VW.inward_heat_flux]])+
    `<form class="m3-heat-add" data-m3-wave-convection><label>${esc(VW.convection)} on <input name="name" value="z1" spellcheck="false" aria-label="convection boundary name"></label>`+
    `<label>h <input name="h" value="10 W/(m^2 K)" spellcheck="false" aria-label="heat transfer coefficient"></label><label>at <input name="ambient" value="300 K" spellcheck="false" aria-label="ambient temperature"></label><button type="submit">Add convection</button></form>`;
   else if(t===MAGNETOSTATICS||t===EDDY)body=(t===EDDY?freq():'')+conductorForm(e)+coilForm(e)+heatField('wfw','walls',VW.flux_walls,list(e.flux_walls));   // M2
   else if(t===PIEZO_MODES)body=heatField('wmc','count',`${VW.mode_count} (1 to 100)`,String(e.mode_count??''))+heatField('wo','order',`${VW.element_order} (1 or 2)`,String(e.element_order??''))+
    heatField('wgnd','ground',VW.ground_electrodes,list(e.ground_electrodes))+heatField('wterm','terminal',VW.terminal_electrode,e.terminal_electrode??'')+
    heatField('wflt','floating',VW.floating_electrodes,list(e.floating_electrodes))+supportForm();
   else if(t===PIEZO_HARMONIC)body=freq()+heatField('wo','order',`${VW.element_order} (1 or 2)`,String(e.element_order??''))+potentialForm()+
    heatField('wflt','floating',VW.floating_electrodes,list(e.floating_electrodes))+supportForm();
   else if(t===TOPOLOGY)body=heatField('wtv','volume_fraction',`${VW.volume_fraction} (0 to 1)`,String(e.volume_fraction??''))+   // R12
    heatField('wtv','filter_radius',VW.filter_radius,e.filter_radius??'')+heatField('wbf','body',`${VW.body_force} (x, y, z)`,componentsOf(e.body_force_density).join(', '))+
    supportForm(['fixed'])+tractionForm()+
    ['penalization_exponent','minimum_stiffness_ratio','move_limit','relative_tolerance','iteration_limit'].map(k=>heatField('wtv',k,TOPOLOGY_WORDS[k],String(e[k]??''))).join('');
   else if(isFlowKind(t))body=flowType()+velocityForm()+tractionForm('z1','0 Pa, 0 Pa, 0 Pa')+   // 3D flow
    heatField('wbf','body',`${VW.body_force} (x, y, z)`,componentsOf(e.body_force_density).join(', '));
   else if(t===PRESSURE)body=freq()+narrowForm()+condForm([['outward_normal_velocity',`${VW.normal_velocity} (m/s, mm/s)`],['prescribed_acoustic_pressure',`${VW.prescribed_pressure} (Pa)`],['specific_acoustic_impedance',`${VW.impedance} (Pa s/m)`]]);
   else body=heatField('wmc','count',`${VW.mode_count} (1 to 100)`,String(e.mode_count??''))+condForm([['prescribed_acoustic_pressure',`${VW.prescribed_pressure} (0 Pa)`]]);
   return `<h3>${esc(waveKindName(t))}</h3><p class="muted">${esc(WAVE_WHAT[t])}${isComplexKind(t)?` ${esc(VW.convention)}`:''}</p>`+refusedLine+body+
    `<div class="m3-actions"><button type="button" data-m3-wave="remove">Remove ${esc(waveKindName(t))}</button></div>`;
  }
  if(selection==='wave:frequency')return `<h3>${esc(t===PRESSURE||t===PIEZO_HARMONIC?VW.frequencies:VW.frequency)}</h3>`+refusedLine+freq();
  if(selection==='wave:volume_fraction'||selection==='wave:filter_radius'){const k=selection.slice(5);   // R12
   return `<h3>${esc(TOPOLOGY_WORDS[k])}</h3>`+refusedLine+heatField('wtv',k,TOPOLOGY_WORDS[k],String(e[k]??''));}
  if(selection==='wave:body_force_density')return `<h3>${esc(VW.body_force)}</h3>`+refusedLine+heatField('wbf','body',`${VW.body_force} (x, y, z)`,componentsOf(e.body_force_density).join(', '));
  if(selection==='wave:optimizer')return `<h3>${esc(VW.optimizer)}</h3>`+refusedLine+
   ['penalization_exponent','minimum_stiffness_ratio','move_limit','relative_tolerance','iteration_limit'].map(k=>heatField('wtv',k,TOPOLOGY_WORDS[k],String(e[k]??''))).join('');
  if(selection==='wave:ground_electrodes')return `<h3>${esc(VW.ground_electrodes)}</h3>`+refusedLine+heatField('wgnd','ground',VW.ground_electrodes,list(e.ground_electrodes));   // M2
  if(selection==='wave:terminal_electrode')return `<h3>${esc(VW.terminal_electrode)}</h3>`+refusedLine+heatField('wterm','terminal',VW.terminal_electrode,e.terminal_electrode??'');
  if(selection==='wave:floating_electrodes')return `<h3>${esc(VW.floating_electrodes)}</h3>`+refusedLine+heatField('wflt','floating',VW.floating_electrodes,list(e.floating_electrodes));
  if(selection==='wave:ports')return `<h3>${esc(VW.ports)}</h3>`+refusedLine+heatField('wp','ports',`${VW.ports} (in order)`,list(e.ports));
  if(selection==='wave:pml')return `<h3>${esc(VW.matched_layer)}</h3>`+refusedLine+heatField('wpml','pml',`${VW.matched_layer} (${VW.matched_layer_hint})`,matchedLayerText(e));
  if(selection==='wave:absorbing')return `<h3>${esc(VW.absorbing)}</h3>`+refusedLine+heatField('wa','absorbing',VW.absorbing,list(e.absorbing));
  if(selection==='wave:element_order')return `<h3>${esc(VW.element_order)}</h3>`+refusedLine+heatField('wo','order',`${VW.element_order} (1 or 2)`,String(e.element_order??''));
  if(selection==='wave:mode_count')return `<h3>${esc(VW.mode_count)}</h3>`+refusedLine+heatField('wmc','count',`${VW.mode_count} (1 to 100)`,String(e.mode_count??''));
  if(selection==='wave:flux_walls')return `<h3>${esc(VW.flux_walls)}</h3>`+refusedLine+heatField('wfw','walls',VW.flux_walls,list(e.flux_walls));
  if(selection==='wave:material'){
   const names=[...new Set([...Object.keys(doc.materials||{}),...usedMaterials(doc)])],mat=n=>doc.materials?.[n]||{};   // a named material may not be listed yet
   const rows=t===DRIVEN?names.map(n=>{const v=mat(n).relative_permittivity;return heatField('weps',n,`${n}, εr`,v===undefined?'':typeof v==='object'?`${v.re} + ${v.im}i`:String(v));}):
    t===MAGNETOSTATICS?names.map(n=>{const m=mat(n),bh=m.bh_model;   // M2: a table curve is shown, kept as written
     return heatField('wmat',`${n}:relative_permeability`,`${n}, μr`,String(m.relative_permeability??''))+heatField('wrem',n,`${n}, B_r (x, y, z)`,(m.remanent_flux_density||[]).join(', '))+
      (bh&&bh.type==='table'?`<p class="muted">${esc(n)}: ${esc(VW.bh_table)}</p>`:heatField('wbh',`${n}:mu`,`${n}, ${VW.initial_permeability}`,String(bh?.initial_relative_permeability??''))+
       heatField('wbh',`${n}:bs`,`${n}, ${VW.saturation}`,bh?.saturation_flux_density??''));}):
    t===EDDY?names.map(n=>['electrical_conductivity','relative_permeability'].map(k=>heatField('wmat',`${n}:${k}`,`${n}, ${k==='electrical_conductivity'?'σ':'μr'}`,String(mat(n)[k]??''))).join('')):
    isFlowKind(t)?names.map(n=>heatField('wmat',`${n}:dynamic_viscosity`,`${n}, η (Pa s)`,String(mat(n).dynamic_viscosity??''))+   // 3D flow
     (t===NAVIER_STOKES3D?heatField('wmat',`${n}:mass_density`,`${n}, ρ`,String(mat(n).mass_density??'')):'')):
    t===TOPOLOGY?[`<p class="muted">${esc(VW.solid_kept)}: ${names.map(n=>`${esc(n)} E ${esc(String(mat(n).youngs_modulus??'—'))}, ν ${esc(String(mat(n).poisson_ratio??'—'))}`).join(' · ')}</p>`]:   // R12
    t===PRESSURE&&e.narrow_ducts?names.map(n=>['speed_of_sound','mass_density','dynamic_viscosity','thermal_conductivity','specific_heat_capacity'].map(k=>heatField('wmat',`${n}:${k}`,`${n}, ${({speed_of_sound:'c',mass_density:'ρ',dynamic_viscosity:'η',thermal_conductivity:'κ',specific_heat_capacity:'c_p'})[k]}`,String(mat(n)[k]??''))).join('')):
    t===PIEZO_MODES||t===PIEZO_HARMONIC?names.map(n=>heatField('wmat',`${n}:mass_density`,`${n}, ρ`,String(mat(n).mass_density??''))+`<p class="muted">${esc(n)}: ${esc(VW.tensors)}</p>`):
    t===INDUCTION?names.map(n=>['electrical_conductivity','relative_permeability','thermal_conductivity'].map(k=>heatField('wmat',`${n}:${k}`,`${n}, ${({electrical_conductivity:'σ',relative_permeability:'μr',thermal_conductivity:'k'})[k]}`,String(mat(n)[k]??''))).join('')):
    names.map(n=>['speed_of_sound','mass_density'].map(k=>heatField('wmat',`${n}:${k}`,`${n}, ${k==='speed_of_sound'?'c':'ρ'}`,String(mat(n)[k]??''))).join(''));
   return `<h3>${esc(VW.materials)}</h3>`+refusedLine+rows.join('');
  }
  let m=/^wave:coil:(.+)$/.exec(selection);
  if(m&&e.coils?.[m[1]]){const c=e.coils[m[1]];
   return `<h3>${esc(VW.coil)} ${esc(m[1])}</h3>`+refusedLine+
    [['center',VW.centre,(c.center||[]).join(', ')],['inner_radius',VW.inner_radius,c.inner_radius],['outer_radius',VW.outer_radius,c.outer_radius],['zmin',VW.zmin,c.zmin],
     ['zmax',VW.zmax,c.zmax],['turns',VW.turns,String(c.turns??'')],['current',VW.current,c.current]].map(([k,l,v])=>heatField('wcoil',`${m[1]}:${k}`,l,v??'')).join('')+
    `<div class="m3-actions"><button type="button" data-m3-wave-uncoil="${esc(m[1])}">Delete</button></div>`;}
  m=/^wave:conductor:(.+)$/.exec(selection);   // M2
  if(m&&e.conductors?.[m[1]]){const c=e.conductors[m[1]];
   return `<h3>${esc(VW.conductor)} ${esc(m[1])}</h3>`+refusedLine+
    [['region',VW.region,c.region],['terminals',VW.terminals,(c.terminals||[]).join(', ')],['current',VW.current,c.current]].map(([k,l,v])=>heatField('wcond',`${m[1]}:${k}`,l,v??'')).join('')+
    `<div class="m3-actions"><button type="button" data-m3-wave-unconductor="${esc(m[1])}">Delete</button></div>`;}
  m=/^wave:narrow:(.+)$/.exec(selection);   // R12
  if(m&&e.narrow_ducts?.[m[1]]){const d=e.narrow_ducts[m[1]];
   return `<h3>${esc(VW.narrow_duct)}</h3><p>In <code>${esc(m[1])}</code>: ${esc(VW[d.cross_section]??d.cross_section)}.</p>`+refusedLine+
    heatField('wnd',`${m[1]}:size`,d.cross_section==='circle'?VW.duct_radius:VW.duct_gap,d.radius??d.gap??'')+heatField('wnd',`${m[1]}:ambient_temperature`,VW.ambient_temperature,d.ambient_temperature)+
    `<div class="m3-actions"><button type="button" data-m3-wave-unnarrow="${esc(m[1])}">Delete</button></div>`;}
  m=/^wave:traction:(.+)$/.exec(selection);
  if(m&&e.traction?.[m[1]])return `<h3>${esc(VW.traction)}</h3><p>On <code>${esc(m[1])}</code>.</p>`+refusedLine+heatField('wtr',m[1],`${VW.traction} (x, y, z)`,componentsOf(e.traction[m[1]]).join(', '))+
   `<div class="m3-actions"><button type="button" data-m3-wave-untraction="${esc(m[1])}">Delete</button></div>`;
  m=/^wave:velocity:(.+)$/.exec(selection);   // 3D flow
  if(m&&e.prescribed_velocity?.[m[1]])return `<h3>${esc(VW.prescribed_velocity)}</h3><p>On <code>${esc(m[1])}</code>.</p>`+refusedLine+heatField('wvel',m[1],`${VW.prescribed_velocity} (x, y, z)`,componentsOf(e.prescribed_velocity[m[1]]).join(', '))+
   `<div class="m3-actions"><button type="button" data-m3-wave-unvelocity="${esc(m[1])}">Delete</button></div>`;
  m=/^wave:support:(.+)$/.exec(selection);
  if(m&&e.supports?.[m[1]]!==undefined)return `<h3>${esc(VW.support)}</h3><p>On <code>${esc(m[1])}</code>.</p>`+refusedLine+heatField('wsup',m[1],`${VW.support} (fixed or roller)`,e.supports[m[1]])+
   `<div class="m3-actions"><button type="button" data-m3-wave-unsupport="${esc(m[1])}">Delete</button></div>`;
  m=/^wave:potential:(.+)$/.exec(selection);
  if(m&&e.electric_potential?.[m[1]]!==undefined)return `<h3>${esc(VW.electric_potential)}</h3><p>On <code>${esc(m[1])}</code>.</p>`+refusedLine+heatField('wpot',m[1],`${VW.electric_potential} (V)`,e.electric_potential[m[1]])+
   `<div class="m3-actions"><button type="button" data-m3-wave-unpotential="${esc(m[1])}">Delete</button></div>`;
  m=/^wave:bc:convection:(.+)$/.exec(selection);
  if(m&&e.convection?.[m[1]]){const c=e.convection[m[1]];
   return `<h3>${esc(VW.convection)}</h3><p>On <code>${esc(m[1])}</code>.</p>`+refusedLine+heatField('wcv',`${m[1]}:h`,VW.heat_transfer_coefficient,c.heat_transfer_coefficient)+
    heatField('wcv',`${m[1]}:t`,VW.ambient_temperature,c.ambient_temperature)+`<div class="m3-actions"><button type="button" data-m3-wave-unbc="convection" data-m3-wave-unbc-name="${esc(m[1])}">Delete</button></div>`;}
  m=/^wave:bc:([a-z_]+):(.+)$/.exec(selection);
  if(m&&e[m[1]]?.[m[2]]!==undefined)return `<h3>${esc({prescribed_temperature:VW.fixed_temperature,inward_heat_flux:VW.inward_heat_flux,prescribed_acoustic_pressure:VW.prescribed_pressure,
   outward_normal_velocity:VW.normal_velocity,specific_acoustic_impedance:VW.impedance}[m[1]]??m[1])}</h3><p>On <code>${esc(m[2])}</code>.</p>`+refusedLine+
   heatField('wbc',`${m[1]}:${m[2]}`,'Value',e[m[1]][m[2]])+`<div class="m3-actions"><button type="button" data-m3-wave-unbc="${esc(m[1])}" data-m3-wave-unbc-name="${esc(m[2])}">Delete</button></div>`;
  return refusedLine;
 }
 // von Mises stress does not judge orthotropic materials: said beside the values of every run that has them
 const vonMisesLine=r=>vonMisesNote(r.values)?`<p class="muted" id="m3-von-mises">${esc(vonMisesNote(r.values))}</p>`:'';
 /** A spinning component's run: how it ended and what to check first, then its numbers. */
 function rotatingRunPage(i,r,u){
  const live=heat.live[i],same=keptRunFor(written(),heat.records)===i,language=chosenLanguage(),T=ROTATING_STRINGS[language];
  const found=rotatingAttention(r,language),state=rotatingState(r),mode=shownMode(i),field=waveFieldOf(r);
  const link=(name,words)=>`<a href="/api/model3d/runs/${esc(live)}/export/${name}" download>${esc(words)}</a> · `;
  return `<h3 data-cad-ko="${esc(`해석 ${i+1} · ${rotatingRunWords('ko')}`)}">Run ${i+1} · ${esc(waveRunWords(r))}</h3>`+stateHtml(finishedState(found),{n:i+1,count:found.length},language)+attentionHtml(found,language)+
   rotatingSections(r,state,{mode,field},language)+solidRunFoot(i,r,live,u,same)+
   `<p class="m3-exports" translate="no" lang="${language}">${live?link('campbell.csv',T.campbell_csv)+link('critical_speeds.csv',T.critical_csv):''}`+
   `${hasShapes(r)?`<button type="button" data-rk-shape-csv>${esc(T.shape_csv)}</button> `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 function waveRunPage(i,rec){     // W1
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i;
  if(isRotatingRecord(r))return rotatingRunPage(i,r,u);
  const field=waveFieldOf(r),q=waveQuantityOf(r,field),menu=menuOf(r),entry=shownMode(i),moist=isMoistureRecord(r),cell=isCellRecord(r),note=moist?moistureNote(field,r.values):cell?cellNote():quantityNote(field);
  const times=moist?moistureTimeTable(r.values):null;
  const noFields=r.result===DRIVEN_RECORD&&r.values.fields_saved===false;
  return `<h3>Run ${i+1} · ${esc(waveRunWords(r))}</h3>`+
   (menu.length?`<label class="m3-field">${esc(menuWord(r))} <select id="m3-mode" data-m3-wave-entry>${menu.map(x=>`<option value="${x.index}"${x.index===entry?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`:'')+
   `<label class="m3-field">Colour by <select id="m3-quantity" data-m3-wave-field>${waveQuantitiesOf(r).map(x=>`<option value="${x.field}"${x.field===field?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (noFields?`<p class="muted" id="m3-field-why">${esc(VW.no_fields)}</p>`:note?`<p class="muted" id="m3-field-why">${esc(note)}</p>`:'')+
   (r.result===DRIVEN_RECORD?`<table class="m3-values" id="m3-scattering"><thead><tr><th scope="col">S</th><th scope="col">|S|</th><th scope="col">dB</th><th scope="col">Phase</th></tr></thead><tbody>`+
    scatteringRows(r.values).map(row=>`<tr>${row.map((c,k)=>k===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')+`</tbody></table>`:'')+
   `<table class="m3-values" id="m3-values"><tbody>${waveValueRows(r.values,r.result).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   (r.result===DRIVEN_RECORD?`<p class="muted" id="m3-lost-power">${esc(VW.lost_power_note)}</p>`:'')+
   (times?`<table class="m3-values" id="m3-times"><thead><tr>${times.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${times.rows.map((row,k)=>`<tr${k+1===entry?' aria-current="true"':''}>${row.map((c,j)=>j===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')}</tbody></table>`:'')+
   (cell?cellTables(r.values).map(t=>`<h4>${esc(t.title)}</h4><div class="m3-tensor"><table class="m3-values" data-m3-tensor><thead><tr>${t.head.map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>${t.rows.map(row=>`<tr>${row.map((c,j)=>j===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')}</tbody></table></div>`).join('')+
    keepHtml(live&&ctx.kept,keepProblem.run===live?keepProblem.text:'',esc):'')+
   vonMisesLine(r)+
   (isComplexRecord(r)?`<p class="muted" id="m3-convention">${esc(VW.convention)}</p>`:'')+solidRunFoot(i,r,live,u,same)+
   `<p class="m3-exports">Export: ${live&&!noFields?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv?field=${field}${menu.length?`&amp;mode=${entry}`:''}" download>Surface ${esc(q?.label??field)} (CSV)</a> · `:''}`+
   `${live&&r.result===DRIVEN_RECORD?`<a href="/api/model3d/runs/${esc(live)}/export/scattering.csv" download>S-parameters (CSV)</a> · `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 // X1: explicit dynamics: its settings, the cost before the run, the run page with the output-time slider
 // B5: a stop in Messages reads as the model's only while the document is the one that ran; after an edit, an earlier one's
 const noticeText=n=>{if(!n.stop)return n.text;const same=!!heat.failure&&canonicalJson(heat.failure.document)===canonicalJson(doc),w=exStopNotice(heat.failure,same);return w.current??w.earlier??n.text;};
 const exShownTime=i=>shownOutput(heat.exTime,i,heat.records[i]);   // B3: an index another model or run left is not this run's
 const exFieldOf=r=>{const f=heat.exField;return exQuantitiesOf(r).some(q=>q.field===f)?f:'displacement_magnitude';};
 function explicitSettings(){
  const e=explicitOf(doc),key=Object.keys(doc.physics)[0],refusedLine=check?.run?.ok===false?`<p class="m3-refused" id="m3-ex-refused">${esc(check.run.refused)}</p>`:'';
  const same=!!heat.failure&&canonicalJson(heat.failure.document)===canonicalJson(doc),stop=exStopNotice(heat.failure,same);   // B5: a stop of an earlier document is not this one's
  const banner=stop.current?`<div class="m3-stopped" id="m3-stopped" role="alert"><p><strong>${esc(stop.current)}</strong></p><p class="muted">Nothing is kept.</p></div>`:
   stop.earlier?`<p class="muted" id="m3-stopped-earlier">${esc(stop.earlier)}</p>`:
   same&&heat.failure?.message?`<p class="m3-refused">${esc(heat.failure.message)}</p>`:'';
  const del=k=>`<div class="m3-actions"><button type="button" data-m3-ex-del="${esc(k)}">Delete</button></div>`;
  const vecIn=(name,label,value,sample='')=>`<label>${esc(label)} <input name="${name}" value="${esc(value)}"${sample?` placeholder="${esc(sample)}"`:''} spellcheck="false" aria-label="${esc(label)}"></label>`;
  // the start the document gives the region the form names, and its body force
  const bfNow=e.body_force_density;
  const startText=k=>{const v=e[k==='iv'?'initial_velocity':'initial_displacement']?.[Object.keys(e.initial_velocity||{})[0]];return v===undefined?'':explicitVectorText(v);};   // a value the document does not have is a sample, not a value
  if(selection==='ex')return `<h3>${esc(XW.kind)}</h3><p class="muted">${esc(XW.what)}</p>`+refusedLine+banner+
   `<form class="m3-heat-add" data-m3-ex-form="support"><label>${esc(XW.supports)} on <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>as <select name="kind" aria-label="support kind"><option value="fixed">Fixed</option><option value="roller">Roller</option></select></label><button type="submit">Add support</button></form>`+
   ['pd','pv'].map(k=>`<form class="m3-heat-add" data-m3-ex-form="${k}"><label>${esc(k==='pd'?XW.prescribed_displacement:XW.prescribed_velocity)} on <input name="name" value="x1" spellcheck="false" aria-label="${k} boundary name"></label>`+
    ['x','y','z'].map(a=>`<label>${a} <input name="${a}" value="" placeholder="free" spellcheck="false" aria-label="${k} ${a} drive"></label>`).join('')+`<button type="submit">Add</button></form>`).join('')+
   `<p class="muted" id="m3-ex-drive-help">${esc(XW.drive_help)}</p>`+
   ['iv','id'].map(k=>`<form class="m3-heat-add" data-m3-ex-form="${k}"><label>${esc(k==='iv'?XW.initial_velocity:XW.initial_displacement)} in <input name="region" value="${esc(Object.keys(e.initial_velocity||{})[0]??'')}" spellcheck="false" aria-label="${k} region"></label>`+
    vecIn('vector','x, y, z',startText(k),k==='iv'?'1 m/s, 0 m/s, 0 m/s':'0 mm, 0 mm, 0 mm')+`<button type="submit">Set</button></form>`).join('')+
   `<form class="m3-heat-add" data-m3-ex-form="tr"><label>${esc(XW.traction)} on <input name="name" value="x1" spellcheck="false" aria-label="traction boundary name"></label>${vecIn('vector','x, y, z','1000 Pa, 0 Pa, 0 Pa')}${vecIn('factor','factor','')}<button type="submit">Add</button></form>`+
   `<form class="m3-heat-add" data-m3-ex-form="bf"><label>${esc(XW.body_force)}</label>${vecIn('vector','x, y, z',bfNow===undefined?'':explicitVectorText(bfNow?.factor!==undefined?bfNow.value:bfNow),'0 N/m^3, 0 N/m^3, -76500 N/m^3')}${vecIn('factor','factor',bfNow?.factor!==undefined?driveText(bfNow.factor):'')}<button type="submit">Set</button></form>`+
   `<p class="muted" id="m3-ex-factor-help">${esc(XW.factor_help)}</p>`+
   `<form class="m3-heat-add" data-m3-ex-form="contact"><label>${esc(XW.contact)} <input name="name" value="wall" spellcheck="false" aria-label="contact name"></label>`+
    `<label>on <input name="boundary" value="x0" spellcheck="false" aria-label="contact boundary"></label><label><select name="surface" aria-label="contact surface"><option value="plane">${esc(XW.plane)}</option><option value="sphere">${esc(XW.sphere)}</option></select></label>`+
    vecIn('point','point / centre','-0.001 mm, 0 mm, 0 mm')+vecIn('normal','normal','1, 0, 0')+vecIn('radius','radius (sphere)','')+vecIn('mu',XW.friction,'')+vecIn('move','moves by','')+vecIn('factor','factor','')+`<button type="submit">Add contact</button></form>`+
   heatField('ex','damping',`${XW.damping} (1/s; empty: none)`,e.mass_proportional_damping_coefficient??'')+
   `<div class="m3-actions"><button type="button" data-m3-ex="remove">${esc(XW.remove)}</button></div>`;
  if(selection==='ex:material'||selection==='materials')return `<h3>${esc(XW.material)}</h3><p class="muted">${esc(XW.material_note)}</p>`+refusedLine+
   Object.entries(doc.materials||{}).map(([n,p])=>heatField('ex',`E:${n}`,`${n}, E`,p.youngs_modulus??'')+heatField('ex',`nu:${n}`,`${n}, ν (≤ ${MAX_POISSON})`,p.poisson_ratio??'')+
    heatField('ex',`rho:${n}`,`${n}, ρ`,p.mass_density??'')).join('')+
   heatField('ex','model',`${XW.model} (neo_hookean, mooney_rivlin or ogden)`,e.model?.type??'neo_hookean')+
   (e.model?.type==='mooney_rivlin'?heatField('ex','c01','C01 fraction',e.model.c01_fraction??''):'');
  if(selection==='ex:step')return `<h3>${esc(XW.kappa)}, ${esc(XW.step)}, ${esc(XW.safety)}</h3>`+refusedLine+
   heatField('ex','kappa',`${XW.kappa} (empty: 1)`,e.contact_penalty_factor??'')+heatField('ex','time_step',`${XW.step} (empty: ${XW.automatic})`,e.time_step??'')+
   heatField('ex','safety_factor',`${XW.safety} (empty: 0.9)`,e.safety_factor??'')+heatField('ex','contact_step_limit',`${XW.cap} (empty: 0.5; null: ${XW.no_cap})`,e.contact_step_limit===null?'null':e.contact_step_limit??'')+heatField('ex','viscosity',`${XW.viscosity} (${XW.viscosity_empty})`,viscosityText(e))+heatField('ex','maximum_element_steps',`${XW.limit} (empty: 1e10)`,e.maximum_element_steps??'');
  if(selection==='ex:study-warning'){const kept=heat.records[keptRunFor(written(),heat.records)];
   return `<h3>W-EXPLICIT-ENERGY-BALANCE</h3>`+(kept?exWarningRows({values:{warnings:(kept.values.warnings||[]).filter(w=>w.code==='W-EXPLICIT-ENERGY-BALANCE')}}):'')+
    heatField('ex','accept:W-EXPLICIT-ENERGY-BALANCE','Acknowledge (a reason; empty: not acknowledged)',e.accept?.['W-EXPLICIT-ENERGY-BALANCE']??'');}
  if(selection==='study'){const t=timesOf(doc),i=keptRunFor(written(),heat.records),est=check?.run?.solve_estimate;
   return `<h3>${esc(XW.study)}</h3>`+refusedLine+banner+
    `<form class="m3-heat-add" data-m3-ex-times><fieldset><legend>${esc(XW.study)}</legend><label>from <input name="start" value="${esc(t.length?showTime(t[0],t):'0 s')}" spellcheck="false"></label>`+
    `<label>to <input name="stop" value="${esc(t.length?showTime(t[t.length-1],t):'1 ms')}" spellcheck="false"></label><label>in <input name="steps" value="${t.length?t.length-1:20}" inputmode="numeric"> intervals</label>`+
    `<label>or a list <input name="list" value="" spellcheck="false" placeholder="0, 1 ms, 2 ms"></label><button type="submit">Set times</button></fieldset></form>`+
    `<p class="muted" id="m3-ex-times">${t.length} output times.</p>`+
    `<section id="m3-ex-cost" aria-label="${esc(XW.cost)}"><h4>${esc(XW.cost)}</h4><p id="m3-ex-cost-line">${esc(est?explicitCostText(est):XW.cost_after_mesh)}</p><p class="muted">${esc(XW.bound)}</p></section>`+
    `<p id="m3-study-why">${esc(i>=0?keptRunText(i,heat.fresh):'')}</p>`;}
  let m=/^ex:(support|pd|pv|id|iv|tr|contact):(.+)$/.exec(selection);
  if(m||selection==='ex:bf'||selection==='ex:damping'){
   if(selection==='ex:damping')return `<h3>${esc(XW.damping)}</h3>`+heatField('ex','damping',`${XW.damping} (1/s; empty: none)`,e.mass_proportional_damping_coefficient??'');
   const k=m?m[1]:'bf',name=m?m[2]:'',src={support:e.supports,pd:e.prescribed_displacement,pv:e.prescribed_velocity,id:e.initial_displacement,iv:e.initial_velocity,
    tr:e.traction,contact:e.contact,bf:{'':e.body_force_density}}[k]?.[name];
   if(src===undefined)return refusedLine;
   const label={support:XW.supports,pd:XW.prescribed_displacement,pv:XW.prescribed_velocity,id:XW.initial_displacement,iv:XW.initial_velocity,tr:XW.traction,contact:XW.contact,bf:XW.body_force}[k];
   const words=k==='pd'||k==='pv'?Object.entries(src).map(([a,d])=>`${a}: ${driveText(d)}`).join('; '):k==='contact'?contactText(src):explicitVectorText(src);
   const pen=k==='contact'?(heat.records[keptRunFor(written(),heat.records)]?.values?.warnings||[]).find(w=>w.code==='W-PENETRATION'):null;
   return `<h3>${esc(label)}${name?` · ${esc(name)}`:''}</h3>`+refusedLine+`<p><code>${esc(words)}</code></p>`+
    (pen?exWarningRows({values:{warnings:[pen]}})+heatField('ex','accept:W-PENETRATION','Acknowledge (a reason; empty: not acknowledged)',e.accept?.['W-PENETRATION']??''):'')+del(selection);}
  return refusedLine+banner;
 }
 function explicitRunPage(i,rec){
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i,t=outputTimes(r),k=exShownTime(i),field=exFieldOf(r);
  const missing=!exFromRecord(r,field,k)&&!(live&&heat.fields.get(`${live}:ex:${field}:${k}`));
  return `<h3>Run ${i+1} · ${esc(XW.run)}</h3>`+
   `<div class="m3-time" id="m3-time"><label for="m3-ex-slider">${esc(XW.time)}</label><input type="range" id="m3-ex-slider" data-m3-ex-time min="0" max="${t.length-1}" step="1" value="${k}" aria-valuetext="${esc(explicitTimeLabel(r,k))}">`+
   `<output id="m3-ex-time-label" for="m3-ex-slider">${esc(explicitTimeLabel(r,k))}</output><small id="m3-ex-kept">${esc(keptText(r))}</small></div>`+
   (missing?`<p class="muted" id="m3-ex-not-kept">${esc(XW.not_kept)}</p>`:'')+
   `<label class="m3-field">${esc(XW.fields)} <select id="m3-quantity" data-m3-ex-field>${exQuantitiesOf(r).map(x=>`<option value="${x.field}"${x.field===field?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   `<label class="m3-field">${esc(XW.scale)} <input id="m3-ex-scale" data-m3-ex-scale value="${esc(heat.exScale)}" inputmode="decimal"></label>`+
   `<p id="m3-deformation" class="m3-picture-label">${esc(exScaleText(heat.exScale))}</p>`+
   `<p class="muted" id="m3-ex-no-stress">${esc(XW.no_stress)}</p>`+
   exWarningRows(r)+
   `<table class="m3-values" id="m3-values"><tbody>${explicitValueRows(r.values,r.document).map(([a,b])=>`<tr><th scope="row">${esc(a)}</th><td>${esc(b)}</td></tr>`).join('')}</tbody></table>`+
   historyGraphs(r,k)+solidRunFoot(i,r,live,u,same).replace('<button type="submit">Probe</button>',`<button type="submit">${esc(XW.probe_time)}</button><button type="button" data-m3-probe-all>${esc(XW.probe_all)}</button>`)+
   (heat.probe?.series?`<figure id="m3-graph-probe">${lineGraph({'|u|':heat.probe.series.time.values.map((x,j)=>[x,heat.probe.series.displacement_magnitude.values[j]])},{title:'|u| at the probe',yUnit:'m',times:t,marker:t[k]})}</figure>`:'')+
   `<p class="m3-exports">Export: ${live?`<a id="m3-ex-history" href="/api/model3d/runs/${esc(live)}/export/history.csv" download>${esc(XW.export_history)}</a> · `+
    `<a href="/api/model3d/runs/${esc(live)}/export/surface.csv?time=${k}&amp;field=${field}" download>${esc(XW.export_surface)}</a> · `+
    (heat.probe?.point&&heat.probe.series?`<a id="m3-probe-csv" href="/api/model3d/runs/${esc(live)}/export/probe.csv?point=${heat.probe.point.map(encodeURIComponent).join(',')}" download>${esc(XW.export_probe)}</a> · `:''):''}`+
   `<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 async function fetchExplicit(i){
  const r=heat.records[i],live=heat.live[i];if(!r||!live)return;
  const k=exShownTime(i),field=exFieldOf(r),key=`${live}:ex:${field}:${k}`;
  if(exFromRecord(r,field,k)||heat.fields.has(key))return;
  try{heat.fields.set(key,await ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?time=${k}&field=${field}`));}
  catch(e){if(!runGone(i,live,e))lastNotice={text:e.message,undo:false};}
 }
 function nonlinearRunPage(i,rec){     // N1
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i;
  const field=nlFieldOf(r),q=nlQuantityOf(r,field),stepped=isSteppedRecord(r),step=shownStep(i),n=lastStep(r),scale=deformation(r);
  const why=!fieldAtStep(r,field,step)?`${q.label} is ${NW.end_only}; step ${step} shows ${nlQuantityOf(r,'displacement_magnitude').label}.`:!inRecord(r,field,step)&&!live?nlRecomputeText(r,field):'';
  const st=stoppedOf(r),axes=heat.curve.get(i)??defaultCurve(r),cols=stepped?curveColumns(r):[],only=lastOnlyFields(r);
  const pick=(id,which,at)=>`<label>${esc(which==='x'?NW.curve_x:NW.curve_y)} <select id="${id}" data-m3-curve-axis="${which}">${cols.map(c=>`<option value="${esc(c.key)}"${c.key===at?' selected':''}>${esc(c.label)}${c.unit?` (${esc(c.unit)})`:''}</option>`).join('')}</select></label>`;
  return `<h3>Run ${i+1} · ${esc(nlRunWords(r))}</h3>`+
   (st?`<div class="m3-stopped" id="m3-stopped" role="alert"><p><strong>${esc(stoppedText(st))}</strong></p><p>${esc(r.error?.message||st.reason)}</p><p class="muted">${esc(NW.stopped_note)}</p></div>`:'')+
   (r.result===FINITE_RECORD?(r.values.warnings||[]).map(w=>`<p class="m3-warning" id="m3-run-warning" role="note">${esc(NW.warning)} ${esc(w.code)}: ${esc(w.message)}${w.acknowledged?` (${esc(NW.accepted)}: ${esc(w.acknowledged)})`:''}</p>`).join(''):'')+
   `<p id="m3-deformation">${esc(scale.text)}</p>`+
   (stepped?`<label class="m3-field">${esc(NW.step)} <select id="m3-step" data-m3-step>${stepsOf(r).map(s=>`<option value="${s.step}"${s.step===step?' selected':''}>${s.step} · ${esc(NW.load_factor)} ${Number(stepFactor(s).toPrecision(6))}</option>`).join('')}</select></label>`:'')+
   `<label class="m3-field">Colour by <select id="m3-quantity" data-m3-nl-field>${nlQuantitiesOf(r).map(x=>`<option value="${x.field}"${x.field===field?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (why?`<p class="muted" id="m3-field-why">${esc(why)}</p>`:'')+
   (only.length&&r.result===FINITE_RECORD?`<p class="muted" id="m3-last-only">${esc(only.length)} of the fields (${esc(nlQuantityOf(r,only[0]).label)}, …) are ${esc(NW.last_only)}.</p>`:'')+
   (cols.length>1?`<section class="m3-curve" id="m3-curve" aria-label="${esc(NW.curve)}"><div class="m3-curve-axes">${pick('m3-curve-x','x',axes.x)}${pick('m3-curve-y','y',axes.y)}</div>`+
    `<div id="m3-curve-graph">${curveSvg(r,{x:axes.x,y:axes.y,step})}</div><p class="muted" id="m3-curve-pick">${esc(NW.curve_pick)} ${esc(NW.curve_halved)}</p>`+
    (r.result===FINITE_RECORD?`<p class="muted" id="m3-curve-mean">${esc(NW.curve_mean)}</p>`:r.result===HYPER_RECORD?`<p class="muted" id="m3-curve-energy">${esc(NW.energy_curve)}</p>`:'')+`</section>`:'')+
   `<table class="m3-values" id="m3-values"><tbody>${nonlinearValueRows(r.values,plainly(r.document),r.result).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   (stepped?`<table class="m3-values" id="m3-steps"><thead><tr>${stepHeader(r.result,r.values).map(h=>`<th scope="col">${esc(h)}</th>`).join('')}</tr></thead><tbody>`+
    stepRows(r.values,r.result).map(row=>`<tr${+row[0]===step?' aria-current="true"':''}>${row.map((c,k)=>k===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')+`</tbody></table><p class="muted" id="m3-step-note">${esc(NW.step_note)}</p>`:'')+
   vonMisesLine(r)+`<p class="muted" id="m3-corner">${esc(CORNER_NOTE)}</p>`+solidRunFoot(i,r,live,u,same)+
   `<p class="m3-exports">Export: ${live&&field!=='displacement'?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv?field=${field}${stepped?`&amp;step=${step}`:''}" download>Surface ${esc(q.label)} (CSV)</a> · `:''}`+
   `${live&&r.result===FINITE_RECORD?`<a id="m3-curve-csv" href="/api/model3d/runs/${esc(live)}/export/force_displacement.csv" download>${esc(NW.export_curve)}</a> · `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 // N1: fetch a held run's field and displacement at the shown step when the record cannot draw them
 async function fetchNonlinear(i){
  const r=heat.records[i],live=heat.live[i];if(!r||!live)return;
  const field=nlDrawnField(i),step=shownStep(i),stepped=isSteppedRecord(r),want=[];
  if(!inRecord(r,field,step))want.push(field);
  if(step!==lastStep(r))want.push('displacement');
  for(const f of want){const key=`${live}:${f}:${step}`;if(heat.fields.has(key))continue;
   try{heat.fields.set(key,await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?field=${f}${stepped?`&step=${step}`:''}`)));}
   catch(e){if(!runGone(i,live,e))lastNotice={text:e.message,undo:false,refusal:true};}}
 }
 // E1, M1: the notice of a finished structure or natural frequency run
 const solidCompleteText=(i,r)=>isExplicitRecord(r)?`Run ${i+1} done: ${explicitValueRows(r.values).find(x=>x[0]===XW.largest_u)?.join(' ')??''} over ${outputTimes(r).length} output times.`:isPrestressedRecord(r)?prestressedCompleteText(i,r):isRotatingRecord(r)?(found=>`${stateText(finishedState(found),{n:i+1,count:found.length})}`)(rotatingAttention(r)):isWaveRecord(r)?waveCompleteText(i,r):isNonlinearRecord(r)?`Run ${i+1} done: ${nonlinearValueRows(r.values,plainly(r.document),r.result)[0]?.join(' ')??''}.`:recordKind(r.result)===MODES_RECORD?`Run ${i+1} done: ${frequencyRows(r.values).length} natural frequencies, the lowest ${frequencyRows(r.values)[0]?.[1]??'—'}.`:
  `Run ${i+1} done: ${structureValueRows(r.values,plainly(r.document))[0]?.join(' ')??''}.`;
 function solidRunFoot(i,r,live,u,same){
  return `<p class="muted">Mesh: ${esc(meshText(r.mesh))}.${same?' These are the current inputs.':' The inputs have changed since this run.'}</p>`+
   `<div class="m3-actions">${same?'':'<button type="button" data-m3-run-act="inputs">Use this run\'s inputs</button>'}${live?'':'<button type="button" data-m3-run-act="recompute">Recompute</button>'}</div>`+
   (live?'':`<p class="muted" id="m3-recompute-why">Recompute this run to cut, probe or export CSV.</p>`)+
   `<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>Probe (${esc(u)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(heat.probe?.point?.[k]??'')}" inputmode="decimal" aria-label="probe ${a}"></label>`).join('')}<button type="submit">Probe</button></fieldset></form>`+
   `<p id="m3-probe-result" aria-live="polite"${heat.probe?.ko?` data-cad-ko="${esc(heat.probe.ko)}"`:''}>${esc(heat.probe?.text||'')}</p>`;
 }
 function structureRunPage(i,rec){     // E1
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i;
  const field=heat.stressField==='temperature'?'von_mises_stress':heat.stressField,q=stressQuantityOf(field),scale=deformation(r);
  return `<h3>Run ${i+1} · Displacement (deformed) · ${esc(q.label)}</h3>`+
   `<p id="m3-deformation">${esc(scale.text)}</p>`+
   `<label class="m3-field">Colour by <select id="m3-quantity" data-m3-stress-field>${STRUCTURE_QUANTITIES.map(x=>`<option value="${x.field}"${x.field===field?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (needsServer(field)&&!live?`<p class="muted" id="m3-field-why">${esc(stressRecomputeText(field))}</p>`:'')+
   `<table class="m3-values" id="m3-values"><tbody>${[...structureValueRows(r.values,plainly(r.document)),...meanStressRows(r.values)].map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   vonMisesLine(r)+`<p class="muted" id="m3-corner">${esc(CORNER_NOTE)}</p>`+(stressNote(r)?`<p class="muted" id="m3-corner-stress">${esc(stressNote(r))}</p>`:'')+solidRunFoot(i,r,live,u,same)+
   `<p class="m3-exports">Export: ${live?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv?field=${field}" download>Surface ${esc(q.label)} (CSV)</a> · `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 function loadedModesRunPage(i,rec){     // natural frequencies under load
  const live=heat.live[i],foot=solidRunFoot(i,rec,live,shownUnit(runLengthUnit(rec)),keptRunFor(written(),heat.records)===i);
  return prestressedRunPage(rec,{index:i,mode:shownMode(i),field:heat.preField,live,foot,esc});
 }
 function modesRunPage(i,rec){     // M1
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i,mode=shownMode(i),n=modeCountOf(r);
  const q=modesQuantityOf(heat.modeField);
  return `<h3>Run ${i+1} · ${esc(SW.frequencies)} · ${esc(SW.mode)} ${mode}</h3>`+
   `<label class="m3-field">${esc(SW.mode)} <select id="m3-mode" data-m3-mode>${Array.from({length:n},(_,k)=>`<option value="${k+1}"${k+1===mode?' selected':''}>${k+1} · ${esc(frequencyRows(r.values)[k][1])}</option>`).join('')}</select></label>`+
   `<label class="m3-field">Colour by <select id="m3-quantity" data-m3-mode-field>${MODES_QUANTITIES.map(x=>`<option value="${x.field}"${x.field===heat.modeField?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (r.surface?.mode_shapes?`<p id="m3-mode-text">${esc(modeText(r,mode))}</p>`:'')+
   `<table class="m3-values" id="m3-frequencies"><thead><tr><th scope="col">${esc(SW.mode)}</th><th scope="col">${esc(SW.frequency)}</th><th scope="col">${esc(SW.residual)}</th><th scope="col"></th></tr></thead><tbody>`+
   frequencyRows(r.values).map(row=>`<tr${+row[0]===mode?' aria-current="true"':''}>${row.map((c,k)=>k===0?`<th scope="row">${esc(c)}</th>`:`<td>${esc(c)}</td>`).join('')}</tr>`).join('')+`</tbody></table>`+
   `<table class="m3-values" id="m3-values"><tbody>${modesValueRows(r.values).map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   `<p class="muted" id="m3-shape-note">${esc(SW.shape_note)} ${esc(q.title)}.</p>`+(stressNote(r)?`<p class="muted" id="m3-corner-stress">${esc(stressNote(r))}</p>`:'')+solidRunFoot(i,r,live,u,same)+
   `<p class="m3-exports">Export: <button type="button" data-m3-modes-csv="frequencies">Frequencies (CSV)</button>`+
   (r.surface?.mode_shapes?` · <button type="button" data-m3-modes-csv="shape">${esc(SW.mode)} ${mode} shape (CSV)</button>`:'')+
   (live?` · <a href="/api/model3d/runs/${esc(live)}/export/surface.csv?field=${heat.modeField}&amp;mode=${mode}" download>Surface ${esc(q.label)} (CSV, server)</a>`:'')+
   ` · <button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 function saveText(name,text){
  const a=globalThis.document.createElement('a');a.href=URL.createObjectURL(new Blob([text],{type:'text/csv'}));a.download=name;a.click();
  setTimeout(()=>URL.revokeObjectURL(a.href),0);
 }
 // S1: Solid mechanics (3D), its elastic constants and supports, and Multiphysics / Thermal expansion
 function stressSettings(){
  const h=heatOf(doc),labels=supportLabels(doc);
  if(selection==='mech')return `<h3>Solid mechanics (3D)</h3><p class="muted">Linear elasticity driven by the steady temperature (mechanics.thermoelastic3d with Heat transfer (3D)). Every outer face without a support is free. Traction and body force come later.</p>`+
   (check?.run?.ok===false?`<p class="m3-refused">${esc(check.run.refused)}</p>`:/^Supports leave /.test(failureHere()?.message??'')?`<p class="m3-refused">${esc(failureHere().message)}</p>`:'')+
   `<form class="m3-heat-add" data-m3-add-support><label>Support on <input name="name" value="z0" spellcheck="false" aria-label="support boundary name"></label>`+
   `<label>as <select name="kind" aria-label="support kind"><option value="fixed">Fixed (all directions)</option><option value="roller">Roller (normal only)</option></select></label><button type="submit">Add support</button></form>`+
   `<p class="muted">A roller takes one plane face normal to x, y or z. Fix one face, or add rollers on three faces normal to x, y and z.</p>`+
   `<div class="m3-actions"><button type="button" data-m3-mechanics="remove">Remove Solid mechanics</button></div>`;
  if(selection==='mech:material')return `<h3>Elastic material</h3><p class="muted">Each region's Young's modulus (Pa), Poisson ratio (−1 < ν < 0.5) and linear expansion coefficient (1/K, signed) come from its material, constant.</p>`+directionRefusal()+
   Object.entries(doc.materials||{}).map(([n,p])=>(!p.orthotropic?heatField('E',n,`${n}, E`,p.youngs_modulus??'')+heatField('nu',n,`${n}, ν`,p.poisson_ratio??'')+heatField('alpha',n,`${n}, α`,p.linear_expansion_coefficient??''):'')+recordInputs(n)).join('')+axesInputs();
  const m=/^mech:support:(.+)$/.exec(selection);
  if(m&&h?.supports?.[m[1]]!==undefined){const kind=h.supports[m[1]],axis=rollerAxis(m[1]);
   return `<h3>${esc(labels[m[1]])}</h3><p>On <code>${esc(m[1])}</code>: ${kind==='fixed'?'u = 0 in all directions.':`the normal component${axis?` (u_${axis})`:''} is 0; the face is free to slide.`}</p>`+
    `<div class="m3-actions"><button type="button" data-m3-unsupport="${esc(m[1])}">Delete</button></div>`;}
  if(selection==='mech:free')return `<h3>Free</h3><p>Every outer face that no support names is free (no traction).</p>`;
  if(selection==='mph'||selection==='mph:expansion')return `<h3>Thermal expansion</h3><p>Heat transfer → Solid mechanics: the steady temperature T expands each region by α (T − T₀), a one-way coupling.</p>`+
   heatField('sfree','T0','Stress-free temperature T₀',h?.stress_free_temperature??STRESS_FREE_DEFAULT);
  return '';
 }
 function stressRunPage(i,rec){
  const r=rec,unit=runLengthUnit(rec),live=heat.live[i],u=shownUnit(unit),same=keptRunFor(written(),heat.records)===i;
  const q=stressQuantityOf(heat.stressField),scale=deformation(r);
  return `<h3>Run ${i+1} · Displacement (deformed) · ${esc(q.label)}</h3>`+
   `<p id="m3-deformation">${esc(scale.text)}</p>`+
   `<label class="m3-field">Colour by <select id="m3-quantity" data-m3-stress-field>${STRESS_QUANTITIES.map(x=>`<option value="${x.field}"${x.field===heat.stressField?' selected':''}>${esc(x.label)}</option>`).join('')}</select></label>`+
   (needsServer(heat.stressField)&&!live?`<p class="muted" id="m3-field-why">${esc(stressRecomputeText(heat.stressField))}</p>`:'')+
   `<table class="m3-values" id="m3-values"><tbody>${[...stressValueRows(r.values,plainly(r.document),u),...valuesRows(withExtremes(r.values,live&&heat.liveValues?.get(live)),unit,{})].map(([k,v])=>`<tr><th scope="row">${esc(k)}</th><td>${esc(v)}</td></tr>`).join('')}</tbody></table>`+
   vonMisesLine(r)+`<p class="muted" id="m3-corner">${esc(CORNER_NOTE)}</p>`+
   `<p class="muted" id="m3-sign">${esc(HEAT_RATE_SIGN)}</p>`+
   `<p class="muted">Mesh: ${esc(meshText(r.mesh))}.${same?' These are the current inputs.':' The inputs have changed since this run.'}</p>`+
   `<div class="m3-actions">${same?'':'<button type="button" data-m3-run-act="inputs">Use this run\'s inputs</button>'}${live?'':'<button type="button" data-m3-run-act="recompute">Recompute</button>'}</div>`+
   (live?'':`<p class="muted" id="m3-recompute-why">Recompute this run to cut, probe or export CSV.</p>`)+
   `<form class="m3-probe" data-m3-probe><fieldset${live?'':' disabled'}><legend>Probe (${esc(u)})</legend>${['x','y','z'].map((a,k)=>`<label>${a} <input name="${a}" value="${esc(heat.probe?.point?.[k]??'')}" inputmode="decimal" aria-label="probe ${a}"></label>`).join('')}<button type="submit">Probe</button></fieldset></form>`+
   `<p id="m3-probe-result" aria-live="polite">${esc(heat.probe?.text||'')}</p>`+
   `<p class="m3-exports">Export: ${live&&heat.stressField!=='displacement'?`<a href="/api/model3d/runs/${esc(live)}/export/surface.csv${heat.stressField==='temperature'?'':`?field=${heat.stressField}`}" download>Surface ${esc(q.label)} (CSV)</a> · `:''}<button type="button" data-m3-run-act="json">Run (JSON)</button></p>`;
 }
 async function setStressField(field){
  heat.stressField=field;heat.cut=null;heat.viewer?.setCut(null);
  const live=heat.live[heat.shown];
  if(needsServer(field)&&live&&!heat.fields.has(`${live}:${field}`)){
   try{heat.fields.set(`${live}:${field}`,await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?field=${field}`)));}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};}
  }
  ctx.render();document.getElementById('m3-quantity')?.focus();
 }
 async function setQuantity(field){
  heat.quantity=field;heat.cut=null;heat.viewer?.setCut(null);
  const live=heat.live[heat.shown];
  if(field==='joule_power_density'&&live&&!heat.fields.has(`${live}:${field}`)){
   try{heat.fields.set(`${live}:${field}`,await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/surface?field=${field}`)));}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};}
  }
  ctx.render();document.getElementById('m3-quantity')?.focus();
 }
 function parametersTable(){
  const params=doc.geometry.parameters||{},info=new Map((check?.parameters||[]).map(p=>[p.name,p]));
  // a refusal about a parameter (E-DOMAIN, E-EXPRESSION-KIND, a cycle) is shown on its row
  const rowProblem=n=>refused&&new RegExp(`^geometry\\.parameters\\.${n}\\b`).test(refused.path||'')?refused.refused:'';
  // V11: two lines per parameter (name, value, Delete; then kind · range · SI value · use), so nothing is clipped in the pane
  const rowsHtml=Object.entries(params).map(([n,p])=>{const i=info.get(n),used=i?.used_by||[],problem=rowProblem(n);
   const facts=[i?.kind||'',p.range?shownText(JSON.stringify(p.range)):'',i?`= ${Number(i.value.toPrecision(6))} ${i.unit}`:''].filter(Boolean);
   return `<tr${problem?' class="has-problem"':''}><th scope="row"><code>${esc(n)}</code></th><td><input data-m3-param="${esc(n)}" value="${esc(p.value)}" aria-label="value of ${esc(n)}"${problem?' aria-invalid="true"':''}>${problem?`<small class="m3-si">${esc(problem)}</small>`:''}</td>`+
    `<td><button type="button" data-m3-unparam="${esc(n)}">Delete</button></td></tr>`+
    `<tr class="m3-param-facts"><td></td><td colspan="2"><small>${esc(facts.join(' · '))}${facts.length?' · ':''}<span class="m3-param-use">${used.length?esc(`used by ${used.length}`):'unused'}</span></small></td></tr>`;}).join('');
  return `<h3>Parameters</h3><table class="m3-params"><thead><tr><th>Name</th><th>Value</th><th></th></tr></thead><tbody>${rowsHtml||'<tr><td colspan="3" class="muted">No parameters.</td></tr>'}</tbody></table>`+   `<form class="m3-param-add"><label>Name <input name="name" spellcheck="false"></label><label>Value <input name="value" spellcheck="false" placeholder="20 um"></label><button type="submit">Add parameter</button></form>`;
 }
 function bindSettings(host){
  host.querySelector('[data-start-sketch]')?.addEventListener('click',startSketch);
  if(pendingFocus){const target=pendingFocus;queueMicrotask(()=>host.querySelector(target)?.focus());}
  host.querySelectorAll('[data-m3-field]').forEach(input=>input.addEventListener('change',()=>{
   const field=[...fieldsOf(doc,selection),...fieldsOf(doc,'domain'),...fieldsOf(doc,'mesh')].find(f=>f.key===input.dataset.m3Field);
   const out=editField(doc,field,input.value,{domain:check?.domain??null});
   if(out.problem){drafts.set(field.key,{raw:input.value,problem:out.problem});ctx.render();ctx.onHistory();return;}
   const moved=movingEdit(doc,out.doc);      // a renamed body is followed; a moving conductor keeps its body and its conductor
   if(moved.problem){drafts.delete(field.key);lastNotice={text:moved.problem,undo:false,refusal:true};ctx.render();return;}
   drafts.delete(field.key);commit(moved.doc);
   if(out.notice){lastNotice={text:out.notice,undo:true};ctx.render();}      // mesh controls that went with the edit
  }));
  host.querySelectorAll('[data-m3-restore]').forEach(b=>b.onclick=()=>{drafts.delete(b.dataset.m3Restore);ctx.render();ctx.onHistory();});
  host.querySelector('#m3-elements')?.addEventListener('change',e=>{pendingFocus='#m3-elements';try{commit(setElementChoice(doc,e.target.value));}catch(err){ctx.notice(err.message);}});
  host.querySelectorAll('[data-m3-act]').forEach(b=>b.onclick=()=>{
   const i=+/^feature:(\d+)$/.exec(selection)[1];
   if(b.dataset.m3Act==='up')move(i,-1);else if(b.dataset.m3Act==='down')move(i,1);
   else if(b.dataset.m3Act==='duplicate'){commit(duplicateFeature(doc,i));selection=`feature:${i+1}`;ctx.render();}
   else remove(i);
  });
  host.querySelector('[data-m3-layer]')?.addEventListener('click',()=>{const i=+/^feature:(\d+)$/.exec(selection)[1];try{commit(addLayer(doc,i));}catch(e){ctx.notice(e.message);}});
  host.querySelectorAll('[data-m3-unlayer]').forEach(b=>b.onclick=()=>{const i=+/^feature:(\d+)$/.exec(selection)[1];
   try{const j=+b.dataset.m3Unlayer,moved=movingEdit(doc,removeLayer(doc,i,j));      // a moving conductor's layer stays: the page edits no motion
    if(moved.problem){lastNotice={text:moved.problem,undo:false,refusal:true};renderDock();return;}
    const text=removedLayerText(doc,i,j);commit(moved.doc);if(text){lastNotice={text,undo:true};ctx.render();}}catch(e){ctx.notice(e.message);}});
  if(/^feature:\d+$/.test(selection))bindExtrude(host,+selection.slice(8),fn=>{try{commit(fn(doc));}catch(e){ctx.notice(e.message);}});
  host.querySelectorAll('[data-m3-add]').forEach(b=>b.onclick=()=>{commit(addFeature(doc,b.dataset.m3Add,{domain:check?.domain??null}));selection=`feature:${doc.geometry.components[componentName(doc)].features.length-1}`;ctx.render();});
  host.querySelectorAll('[data-m3-param]').forEach(input=>input.addEventListener('change',()=>{try{commit(setParameter(doc,input.dataset.m3Param,input.value));}catch(e){ctx.notice(e.message);}}));
  host.querySelectorAll('[data-m3-unparam]').forEach(b=>b.onclick=()=>{
   const name=b.dataset.m3Unparam,used=(check?.parameters||[]).find(p=>p.name===name)?.used_by||[];
   try{commit(deleteParameter(doc,name,used));}catch(e){ctx.notice(e.message);lastNotice={text:e.message,undo:false,refusal:true};renderDock();}
  });
  const form=host.querySelector('.m3-param-add');
  if(form)form.onsubmit=e=>{e.preventDefault();try{commit(addParameter(doc,form.elements.name.value.trim(),form.elements.value.value));}catch(err){ctx.notice(err.message);}};
  host.querySelectorAll('[data-m3-heat]').forEach(input=>input.addEventListener('change',()=>{
   const kind=input.dataset.m3Heat,key=input.dataset.m3Key,id=`${kind}:${key}`;
   try{
    const next=kind==='fixed'?setFixedFeatureValue(doc,routeNow()??rememberedRoute(routeMemo,doc),key,input.value):kind==='source'?setHeatSource(doc,key,input.value):
     kind==='c'?setHeatCapacity(doc,key,input.value):kind==='initial'?setInitialTemperature(doc,input.value):
     kind==='sigma'?setElectricalConductivity(doc,key,input.value):kind==='pot'?setPotential(doc,key,input.value):
     kind==='E'?setYoungsModulus(doc,key,input.value):kind==='nu'?setPoissonRatio(doc,key,input.value):kind==='alpha'?setExpansionCoefficient(doc,key,input.value):   // S1
     kind==='rho'?setMassDensity(doc,key,input.value):kind==='modes'?setModeCount(doc,input.value):   // E1, M1
     kind==='sy'?setPlasticProperty(doc,key,'yield_stress',input.value):kind==='hiso'?setPlasticProperty(doc,key,'isotropic_hardening_modulus',input.value):
     kind==='hkin'?setPlasticProperty(doc,key,'kinematic_hardening_modulus',input.value):kind==='lf'?setLoadFactors(doc,input.value):kind==='ls'?setLoadSteps(doc,input.value):   // N1
     kind==='nlo'?setFiniteOrder(doc,input.value):kind==='nlmd'?setMeanDilatation(doc,input.value):kind==='nlcf'?setCurvedFaces(doc,input.value):
     kind==='nlacc'?setLockingAccept(doc,input.value):
     kind==='mu'?setFriction(doc,input.value,key==='entry'?null:key.slice(5)):kind==='c01'?setC01Fraction(doc,input.value):kind==='ogden'?setOgdenTerms(doc,input.value):   // F1
     kind==='wf'?setWaveFrequency(doc,input.value):kind==='wp'?setPorts(doc,input.value):kind==='wa'?setAbsorbing(doc,input.value):kind==='wpml'?setMatchedLayer(doc,input.value):   // W1
     kind==='wo'?setElementOrder(doc,input.value):kind==='weps'?setPermittivity(doc,key,input.value):kind==='wfw'?setFluxWalls(doc,input.value):
     kind==='pm'?setPrestressedField(doc,key,input.value):
     kind==='rec'?setRecordValue(doc,key.slice(0,key.lastIndexOf(':')),key.slice(key.lastIndexOf(':')+1),input.value):
     kind==='mo'?setMoistureField(doc,key,input.value):kind==='wmc'?setWaveModeCount(doc,input.value):kind==='wmat'?setMaterialValue(doc,key.split(':')[0],key.split(':')[1],input.value):
     kind==='wcoil'?setCoilValue(doc,key.split(':')[0],key.split(':')[1],input.value):
     kind==='wcond'?setConductorValue(doc,key.split(':')[0],key.split(':')[1],input.value):kind==='wrem'?setRemanence(doc,key,input.value):   // M2
     kind==='wbh'?setBhModel(doc,key.split(':')[0],bhPair(key,input.value)):kind==='wsup'?setPiezoSupport(doc,key,input.value):
     kind==='wgnd'?setGroundElectrodes(doc,input.value):kind==='wterm'?setTerminalElectrode(doc,input.value):kind==='wflt'?setFloatingElectrodes(doc,input.value):
     kind==='wpot'?setElectrodePotential(doc,key,input.value):
     kind==='wnd'?setNarrowDuct(doc,key.split(':')[0],narrowValues(key,input.value)):kind==='wtr'?setTopologyTraction(doc,key,input.value):   // R12
     kind==='rk'?setRotatingValue(doc,key,input.value):kind==='wbf'?setTopologyBodyForce(doc,input.value):kind==='wvel'?setFlowVelocity(doc,key,input.value):   // 3D flow
     kind==='wtv'?setTopologyValue(doc,key,input.value):
     kind==='wbc'?setCondition(doc,key.split(':')[0],key.slice(key.indexOf(':')+1),input.value):
     kind==='wcv'?setConvection(doc,key.split(':')[0],...convectionPair(key,input.value)):
     kind==='ex'?setExplicitValue(doc,key,input.value):   // X1
     kind==='sfree'?setStressFree(doc,input.value):setConductivity(doc,key,input.value);
    drafts.delete(id);commit(next);
    // Messages follows the value: the notice of a fixed temperature says the one now in the model
    if(kind==='fixed')lastNotice={text:`Fixed temperature ${heatOf(next).prescribed_temperature[key]} on ${key}.`,undo:true};
    else if(lastNotice&&/^Fixed temperature /.test(lastNotice.text))lastNotice=null;
    renderDock();
   }catch(e){drafts.set(id,{raw:input.value,problem:e.message});ctx.render();ctx.onHistory();}
  }));
  host.querySelectorAll('[data-m3-restore]').forEach(b=>{if(/^(fixed|source|k|c|initial|sigma|pot|E|nu|alpha|sfree|rho|modes|sy|hiso|hkin|lf|ls|mu|c01|ogden|wf|wp|wa|wpml|wo|weps|wfw|wmc|wmat|wcoil|wbc|wcv|wvel|wtr|wbf|wcond|wrem|wbh|wsup|wgnd|wterm|wflt|wpot|wnd|wtr|wbf|wtv|mo|pm|rec):/.test(b.dataset.m3Restore))b.onclick=()=>{drafts.delete(b.dataset.m3Restore);ctx.render();ctx.onHistory();};});
  host.querySelectorAll('[data-m3-unfixed]').forEach(b=>b.onclick=()=>{commit(removeFixedFeature(doc,routeNow(),b.dataset.m3Unfixed));selection='heat';lastNotice={text:`Fixed temperature on ${b.dataset.m3Unfixed} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-unsource]').forEach(b=>b.onclick=()=>{commit(removeHeatSource(doc,b.dataset.m3Unsource));selection='heat';lastNotice={text:`Heat source in ${b.dataset.m3Unsource} deleted; Undo restores it.`,undo:true};ctx.render();});
  const addFixed=host.querySelector('[data-m3-add-fixed]');
  host.querySelector('#m3-fixed-from-face')?.addEventListener('click',()=>{
   const f=pickedFace();if(!f)return;
   const why=host.querySelector('#m3-fixed-from-face-why');
   if(faceRouteProblem(routeNow(),{checking,refused})){why.textContent=faceRouteProblem(routeNow(),{checking,refused});return;}      // the current document's route only
   const name=styledBoundaryName(f,doc,lastGood,doc.geometry.components[componentName(doc)].features.map(x=>x.name),routeNow());      // Y6b-2
   if(!name){why.textContent=`No single name selects face ${f.id} alone.`;return;}
   addFixed.elements.name.value=name;why.textContent=`Filled from the picked face ${f.id}: ${name}.`;addFixed.elements.value.focus();});
  // Add fixed temperature takes the same server-checked edit as Use for → Fixed temperature (fixedOn)
  if(addFixed)addFixed.onsubmit=e=>{e.preventDefault();fixedOn(addFixed.elements.name.value.trim(),addFixed.elements.value.value);};
  const addSource=host.querySelector('[data-m3-add-source]');
  if(addSource)addSource.onsubmit=e=>{e.preventDefault();const region=addSource.elements.region.value;
   try{commit(setHeatSource(doc,region,addSource.elements.value.value));selection=`heat:source:${region}`;ctx.render();}catch(err){ctx.notice(err.message);lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  host.querySelectorAll('[data-m3-run-act]').forEach(b=>b.onclick=()=>runAction(b.dataset.m3RunAct));
  // T1: the study, the times, the source window, the time slider, the colour range, the probe over time
  host.querySelectorAll('[data-m3-study]').forEach(b=>b.onclick=()=>{
   try{const out=switchStudy(doc,b.dataset.m3Study);if(out.doc===doc)return;commit(out.doc);lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();}});
  const times=host.querySelector('[data-m3-times]');
  // uneven times stand in the list; a range typed beside them takes their place
  if(times)times.onsubmit=e=>{e.preventDefault();const f=times.elements,ranged=['start','stop','steps'].some(k=>f[k].value!==f[k].defaultValue);
   const listed=f.list.value.trim()&&(f.list.value!==f.list.defaultValue||!ranged);
   try{const next=unchangedForm(times)?doc:listed?setTimesList(doc,f.list.value):setTimesRange(doc,f.start.value,f.stop.value,f.steps.value);drafts.delete('times:study');times.reset?.();      // applied: what was typed ("0" for "0 s") is not kept as text still to apply
    if(next===doc)ctx.render();else commit(next);}      // the times the form shows are the document's: no edit
   catch(err){drafts.set('times:study',{raw:'',problem:err.message});ctx.render();}};
  const win=host.querySelector('[data-m3-window]');
  if(win)win.onsubmit=e=>{e.preventDefault();const f=win.elements;if(unchangedForm(win))return;
   try{const next=f.when.value==='always'?setSourceWindow(doc,'always'):setSourceWindow(doc,f.on.value,f.off.value);commit(next);}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  host.querySelectorAll('[data-m3-te]').forEach(input=>input.addEventListener('change',()=>{
   const group=input.dataset.m3Te,key=input.dataset.m3TeKey,draft=`te:${group}|${key}`;
   try{const next=setThermoValue(doc,group,key,input.value);drafts.delete(draft);if(next===doc)ctx.render();else commit(next);}
   catch(e){drafts.set(draft,{raw:input.value,problem:e.message,ko:e.ko});ctx.render();ctx.onHistory();}}));
  host.querySelector('[data-m3-te-field]')?.addEventListener('change',e=>showThermo(heat.shown,{field:e.target.value,focus:'m3-quantity'}));
  host.querySelector('[data-m3-te-time]')?.addEventListener('change',e=>showThermo(heat.shown,{time:+e.target.value,focus:'m3-time-slider'}));
  host.querySelector('[data-m3-te-range]')?.addEventListener('change',e=>{heat.range=e.target.value;ctx.render();document.getElementById('m3-time-range')?.focus();});
  host.querySelector('[data-m3-te-side]')?.addEventListener('change',e=>{heat.teSide.set(heat.records[heat.shown].run,e.target.value);ctx.render();document.getElementById('m3-te-side')?.focus();});
  const slider=host.querySelector('[data-m3-time]');
  if(slider)slider.onchange=()=>setTime(heat.shown,+slider.value);
  host.querySelector('[data-m3-range]')?.addEventListener('change',e=>{heat.range=e.target.value;ctx.render();});
  // J1: Electric currents, its fixed potentials and grounds, the quantity shown
  host.querySelectorAll('[data-m3-electric]').forEach(b=>b.onclick=()=>{
   try{const out=changedPhysics(doc,b.dataset.m3Electric==='add'?addElectricCurrents(doc):removeElectricCurrents(doc),regionsNow());if(out.doc===doc)return;
    commit(out.doc);selection=b.dataset.m3Electric==='add'?'elec':'heat';lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();}});
  for(const [sel,fn] of [['[data-m3-add-potential]',f=>setPotential(doc,f.elements.name.value,f.elements.value.value)],['[data-m3-add-ground]',f=>addGround(doc,f.elements.name.value)]]){
   const f=host.querySelector(sel);
   if(f)f.onsubmit=e=>{e.preventDefault();try{const name=f.elements.name.value.trim();commit(fn(f));selection=`elec:fixed:${name}`;ctx.render();}catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  }
  host.querySelectorAll('[data-m3-unpot]').forEach(b=>b.onclick=()=>{const label=terminalLabels(doc)[b.dataset.m3Unpot];
   commit(removePotential(doc,b.dataset.m3Unpot));selection='elec';lastNotice={text:`${label} on ${b.dataset.m3Unpot} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelector('[data-m3-quantity]:not([data-m3-stress-field])')?.addEventListener('change',e=>setQuantity(e.target.value));
  // S1: Solid mechanics, its supports, the field a stress run is coloured by
  host.querySelector('[data-m3-stress-field]')?.addEventListener('change',e=>setStressField(e.target.value));
  host.querySelectorAll('[data-m3-mechanics]').forEach(b=>b.onclick=()=>{
   try{if(b.dataset.m3Mechanics==='add'){const next=addSolidMechanics(doc);if(next===doc)return;commit(next);selection='mech';lastNotice=null;}
    else{const out=changedPhysics(doc,removeSolidMechanics(doc),regionsNow());if(out.doc===doc)return;commit(out.doc);selection='heat';lastNotice=out.notice?{text:out.notice,undo:true}:null;}
    ctx.render();}
   catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();}});
  const addSupport=host.querySelector('[data-m3-add-support]');
  if(addSupport)addSupport.onsubmit=e=>{e.preventDefault();
   try{const name=addSupport.elements.name.value.trim();commit(setSupport(doc,name,addSupport.elements.kind.value));selection=`mech:support:${name}`;ctx.render();}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  host.querySelectorAll('[data-m3-unsupport]').forEach(b=>b.onclick=()=>{const label=supportLabels(doc)[b.dataset.m3Unsupport];
   commit(removeSupport(doc,b.dataset.m3Unsupport));selection='mech';lastNotice={text:`${label} on ${b.dataset.m3Unsupport} deleted; Undo restores it.`,undo:true};ctx.render();});
  // E1, M1: Structure and Natural frequencies, their supports, loads, mode and mode shape quantity
  const solidEdit=(fn,next)=>{try{commit(fn());if(next)selection=next;ctx.render();}catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  host.querySelectorAll('[data-m3-solid]').forEach(b=>b.onclick=()=>{
   const what=b.dataset.m3Solid;let out;
   try{out=changedPhysics(doc,what==='structure'?addStructure(doc):what==='modes'?addModes(doc):what==='prestressed'?addPrestressed(doc):what==='remove-prestressed'?removePrestressed(doc):removeSolid(doc),regionsNow());}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();return;}      // a switch the model's materials refuse
   if(out.doc===doc)return;commit(out.doc);selection=what.startsWith('remove')?'heat':what==='prestressed'?'pre':'solid';lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();});
  const solidSupport=host.querySelector('[data-m3-add-solid-support]');
  if(solidSupport)solidSupport.onsubmit=e=>{e.preventDefault();const name=solidSupport.elements.name.value.trim();
   solidEdit(()=>setSolidSupport(doc,name,solidSupport.elements.kind.value),`solid:support:${name}`);};
  host.querySelectorAll('[data-m3-solid-unsupport]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3SolidUnsupport,label=supportLabels(doc)[key];
   commit(removeSolidSupport(doc,key));selection='solid';lastNotice={text:`${label} on ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  const traction=host.querySelector('[data-m3-add-traction]');
  if(traction)traction.onsubmit=e=>{e.preventDefault();const name=traction.elements.name.value.trim();
   solidEdit(()=>setTraction(doc,name,['x','y','z'].map(a=>traction.elements[a].value)),`solid:traction:${name}`);};
  const pressure=host.querySelector('[data-m3-add-pressure]');
  if(pressure)pressure.onsubmit=e=>{e.preventDefault();const name=pressure.elements.name.value.trim();
   solidEdit(()=>setGaugePressure(doc,name,pressure.elements.value.value),`solid:gauge_pressure:${name}`);};
  const body=host.querySelector('[data-m3-body]');
  if(body)body.onsubmit=e=>{e.preventDefault();if(!unchangedForm(body))solidEdit(()=>setBodyForce(doc,['x','y','z'].map(a=>body.elements[a].value)),'solid:body');};
  host.querySelector('[data-m3-unbody]')?.addEventListener('click',()=>solidEdit(()=>setBodyForce(doc,null),'solid'));
  host.querySelectorAll('[data-m3-unload]').forEach(b=>b.onclick=()=>{const label=loadLabels(doc)[`${b.dataset.m3Unload}:${b.dataset.m3UnloadName}`];
   commit(removeLoad(doc,b.dataset.m3Unload,b.dataset.m3UnloadName));selection='solid';lastNotice={text:`${label} on ${b.dataset.m3UnloadName} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelector('[data-m3-mode]')?.addEventListener('change',e=>{heat.mode.set(heat.shown,+e.target.value);heat.cut=null;heat.viewer?.setCut(null);heat.probe=null;ctx.render();document.getElementById('m3-mode')?.focus();});
  host.querySelector('[data-m3-mode-field]')?.addEventListener('change',e=>{heat.modeField=e.target.value;heat.cut=null;heat.viewer?.setCut(null);ctx.render();document.getElementById('m3-quantity')?.focus();});
  // X1: explicit dynamics: add and remove, the forms, delete, the times, the slider, the field and the scale
  host.querySelectorAll('[data-m3-ex]').forEach(b=>b.onclick=()=>{
   let out;
   try{out=b.dataset.m3Ex==='add'?addExplicit(doc,editableRegions(check)):removeExplicit(doc);}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();return;}      // a switch the model's materials refuse
   if(out.doc===doc)return;commit(out.doc);selection=b.dataset.m3Ex==='add'?'ex':'heat';lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();});
  host.querySelectorAll('[data-m3-ex-form]').forEach(f=>f.onsubmit=e=>{e.preventDefault();
   const values=Object.fromEntries([...f.elements].filter(x=>x.name).map(x=>[x.name,x.value]));
   if(['iv','id','bf'].includes(f.dataset.m3ExForm)&&unchangedForm(f))return;      // the document's own value as it is shown, or none
   try{const out=explicitForm(doc,f.dataset.m3ExForm,values);commit(out.doc);selection=out.selection;ctx.render();}
   catch(err){lastNotice={text:err.message,undo:false};renderDock();}});
  host.querySelectorAll('[data-m3-ex-del]').forEach(b=>b.onclick=()=>{try{commit(deleteExplicit(doc,b.dataset.m3ExDel));selection='ex';
   lastNotice={text:`${b.dataset.m3ExDel.split(':').slice(1).join(' ')} deleted; Undo restores it.`,undo:true};ctx.render();}catch(err){lastNotice={text:err.message,undo:false};renderDock();}});
  const exTimes=host.querySelector('[data-m3-ex-times]');
  if(exTimes)exTimes.onsubmit=e=>{e.preventDefault();if(unchangedForm(exTimes))return;const f=exTimes.elements;
   try{commit(setExplicitTimes(doc,{start:f.start.value,stop:f.stop.value,steps:f.steps.value,list:f.list.value}));}catch(err){lastNotice={text:err.message,undo:false};renderDock();}};
  const exSlider=host.querySelector('[data-m3-ex-time]');
  if(exSlider){const show=async()=>{const i=heat.shown;heat.exTime.set(i,+exSlider.value);heat.cut=null;heat.viewer?.setCut(null);await fetchExplicit(i);ctx.render();document.getElementById('m3-ex-slider')?.focus();};
   exSlider.onchange=show;exSlider.oninput=()=>{const r=heat.records[heat.shown];const lab=document.getElementById('m3-ex-time-label');if(lab&&r)lab.textContent=explicitTimeLabel(r,+exSlider.value);};}
  host.querySelector('[data-m3-ex-field]')?.addEventListener('change',async e=>{heat.exField=e.target.value;heat.cut=null;heat.viewer?.setCut(null);await fetchExplicit(heat.shown);ctx.render();document.getElementById('m3-quantity')?.focus();});
  host.querySelector('[data-m3-ex-scale]')?.addEventListener('change',e=>{const v=Number(e.target.value);if(Number.isFinite(v)&&v>=0)heat.exScale=v;ctx.render();document.getElementById('m3-ex-scale')?.focus();});
  // Natural frequencies under load: a support, a static support, a load, Delete, and the view and quantity shown
  host.querySelectorAll('[data-m3-pre-add]').forEach(f=>f.onsubmit=e=>{e.preventDefault();const key=f.dataset.m3PreAdd,name=f.elements.name.value.trim();
   solidEdit(()=>setPrestressedField(doc,`${key}:${name}`,f.elements.value.value),`pre:${key}:${name}`);});
  host.querySelectorAll('[data-m3-pre-remove]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3PreRemove;
   commit(setPrestressedField(doc,key,''));selection='pre';lastNotice={text:`${key.slice(key.indexOf(':')+1)} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelector('[data-m3-pre-same]')?.addEventListener('click',()=>solidEdit(()=>useSameSupports(doc),'pre:static'));
  const showField=(field,focus)=>{heat.preField=field;heat.cut=null;heat.viewer?.setCut(null);ctx.render();document.getElementById(focus)?.focus();};
  host.querySelector('[data-m3-pre-view]')?.addEventListener('change',e=>showField(prestressedQuantitiesOf(e.target.value)[0].field,'m3-pre-view'));
  host.querySelector('[data-m3-pre-field]')?.addEventListener('change',e=>showField(e.target.value,'m3-quantity'));
  // N1: Contact, Plasticity and Large deformation, their keys, the quantity and the load step shown
  host.querySelectorAll('[data-m3-nl]').forEach(b=>b.onclick=()=>{
   const what=b.dataset.m3Nl;let out;
   try{out=changedPhysics(doc,what==='contact'?addContact(doc):what==='plasticity'?addPlasticity(doc):what==='hyper'?addLargeDeformation(doc):
    what==='finite'?addFinitePlasticity(doc):removeNonlinear(doc),regionsNow());}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();return;}      // a switch the model's materials refuse
   if(out.doc===doc)return;commit(out.doc);selection=what==='remove'?'heat':'solid';lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();});
  const nlEdit=(fn,next)=>{try{commit(fn());if(next)selection=next;ctx.render();}catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  const nlSupport=host.querySelector('[data-m3-nl-support]');
  if(nlSupport)nlSupport.onsubmit=e=>{e.preventDefault();const name=nlSupport.elements.name.value.trim();nlEdit(()=>setNlSupport(doc,name,nlSupport.elements.kind.value),`solid:support:${name}`);};
  const nlPrescribed=host.querySelector('[data-m3-nl-prescribed]');
  if(nlPrescribed)nlPrescribed.onsubmit=e=>{e.preventDefault();const el=nlPrescribed.elements,name=el.name.value.trim();
   nlEdit(()=>setPrescribedDisplacement(doc,name,{x:el.x.value,y:el.y.value,z:el.z.value}),`nl:prescribed:${name}`);};
  const nlPair=host.querySelector('[data-m3-nl-pair]');
  if(nlPair)nlPair.onsubmit=e=>{e.preventDefault();const el=nlPair.elements,name=el.pair.value.trim();
   nlEdit(()=>{const next=setContactPair(doc,name,{slave:el.slave.value,master:el.master.value});
    return el.friction.value.trim()?setFriction(next,el.friction.value,name):next;},`nl:pair:${name}`);};   // F1: an optional pair coefficient
  const nlPlane=host.querySelector('[data-m3-nl-plane]');
  if(nlPlane)nlPlane.onsubmit=e=>{e.preventDefault();const el=nlPlane.elements,name=el.pair.value.trim();
   nlEdit(()=>setContactPair(doc,name,{slave:el.slave.value,plane:{point:['x','y','z'].map(a=>el[`p${a}`].value),normal:['x','y','z'].map(a=>el[`n${a}`].value),
    displacement:['x','y','z'].map(a=>el[`d${a}`].value)}}),`nl:pair:${name}`);};
  host.querySelectorAll('[data-m3-nl-unsupport]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3NlUnsupport,label=supportLabels(doc)[key];
   commit(removeNlSupport(doc,key));selection='solid';lastNotice={text:`${label} on ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-nl-unprescribe]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3NlUnprescribe;
   commit(removePrescribedDisplacement(doc,key));selection='solid';lastNotice={text:`${NW.prescribed} on ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-nl-unpair]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3NlUnpair;
   commit(removeContactPair(doc,key));selection='solid';lastNotice={text:`${NW.pair} ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelector('[data-m3-nl-model]')?.addEventListener('change',e=>{nlEdit(()=>setModel(doc,e.target.value),selection);
   document.getElementById('m3-nl-model')?.focus();});   // F1
  host.querySelector('[data-m3-nl-field]')?.addEventListener('change',async e=>{const i=heat.shown,r=heat.records[i];if(!r)return;
   heat.nlField.set(r.result,e.target.value);heat.cut=null;heat.viewer?.setCut(null);await fetchNonlinear(i);ctx.render();document.getElementById('m3-quantity')?.focus();});
  // the shown step: the step select and a dot of the load-path curve set the same state (N2)
  const showStep=async(step,focus)=>{const i=heat.shown;if(i===null)return;
   heat.step.set(i,step);heat.cut=null;heat.viewer?.setCut(null);await fetchNonlinear(i);ctx.render();document.getElementById(focus)?.focus();};
  host.querySelector('[data-m3-step]')?.addEventListener('change',e=>showStep(+e.target.value,'m3-step'));
  host.querySelectorAll('[data-m3-curve-step]').forEach(dot=>dot.addEventListener('click',()=>showStep(+dot.dataset.m3CurveStep,'m3-step')));
  host.querySelectorAll('[data-m3-curve-axis]').forEach(sel=>sel.addEventListener('change',()=>{const i=heat.shown;if(i===null)return;
   const now=heat.curve.get(i)??defaultCurve(heat.records[i]);heat.curve.set(i,{...now,[sel.dataset.m3CurveAxis]:sel.value});ctx.render();
   document.getElementById(`m3-curve-${sel.dataset.m3CurveAxis}`)?.focus();}));
  // W1: the electromagnetic and acoustic kinds: add or remove, coils, conditions, the menu entry and the quantity shown
  // a spinning component: its settings, and what of a run is shown
  const rkEdit=(fn,id)=>{try{commit(fn());ctx.render();}catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}if(id)document.getElementById(id)?.focus();};
  host.querySelector('[data-rk-static]')?.addEventListener('change',e=>rkEdit(()=>setStaticForm(doc,e.target.value),'rk-static'));
  host.querySelector('[data-rk-axisymmetric]')?.addEventListener('change',e=>rkEdit(()=>setAxisymmetric(doc,e.target.checked),'rk-axisymmetric'));
  host.querySelectorAll('[data-rk-unsupport]').forEach(b=>b.onclick=()=>rkEdit(()=>removeRotatingSupport(doc,b.dataset.rkUnsupport)));
  const rkSupport=host.querySelector('[data-rk-support]');
  if(rkSupport)rkSupport.onsubmit=e=>{e.preventDefault();rkEdit(()=>setRotatingSupport(doc,rkSupport.elements.name.value.trim(),rkSupport.elements.kind.value));};
  const rkShow=(change,id)=>{const r=heat.records[heat.shown];if(!r||!isRotatingRecord(r))return;heat.rotating.set(r,{...rotatingState(r),...change});
   if('speed' in change||'phase' in change){heat.cut=null;heat.viewer?.setCut(null);}ctx.render();document.getElementById(id)?.focus();};
  host.querySelector('[data-rk-speed]')?.addEventListener('change',e=>rkShow({speed:+e.target.value},'rk-speed'));
  host.querySelector('[data-rk-phase]')?.addEventListener('change',e=>rkShow({phase:+e.target.value},'rk-phase'));
  host.querySelectorAll('[data-rk-frame]').forEach(b=>b.addEventListener('change',()=>{rkShow({frame:b.value},null);document.querySelector(`[data-rk-frame][value="${b.value}"]`)?.focus();}));
  host.querySelector('#rk-diagram')?.addEventListener('click',e=>{const at=e.target.closest('[data-rk-point]')?.dataset.rkPoint;if(at)rkShow({speed:+at.split(':')[0]},'rk-speed');});
  host.querySelector('[data-rk-shape-csv]')?.addEventListener('click',()=>{const i=heat.shown,r=heat.records[i],mode=shownMode(i),url=URL.createObjectURL(new Blob([shapeCsv(r,mode)],{type:'text/csv'}));
   const a=document.createElement('a');a.href=url;a.download=`run-${i+1}-mode-${mode}.csv`;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);});
  const waveEdit=(fn,next)=>{try{commit(fn());if(next)selection=next;ctx.render();}catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}};
  host.querySelectorAll('[data-m3-wave]').forEach(b=>b.onclick=()=>{
   try{const what=b.dataset.m3Wave,out=changedPhysics(doc,what==='remove'?removeWave(doc):addWave(doc,what),regionsNow());if(out.doc===doc)return;
    commit(out.doc);selection=what==='remove'?'heat':'wave';lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}});
  // the moisture kinds: a humidity, a support, the temperatures, the stored times, impermeable, Delete
  for(const [form,fn,next] of [
   ['humidity',f=>setHumidity(doc,f.name.value,f.value.value),f=>`wave:humidity:${f.name.value.trim()}`],
   ['support',f=>setMoistureSupport(doc,f.name.value,f.kind.value),f=>`wave:support:${f.name.value.trim()}`],
   ['temperatures',f=>setTemperatures(doc,f.temperature.value,f.stress_free.value),()=>selection],
   ['times',f=>setStoredRange(doc,f.from.value,f.to.value,f.steps.value),()=>selection],['list',f=>setStoredList(doc,f.list.value),()=>selection]]){
   const at=host.querySelector(`[data-m3-moisture-${form}]`);
   if(at)at.onsubmit=e=>{e.preventDefault();const f=Object.fromEntries([...at.elements].filter(x=>x.name).map(x=>[x.name,x]));
    if(form!=='humidity'&&form!=='support'&&unchangedForm(at))return;      // the times or the temperatures as they are
    if(form==='humidity'&&!f.value.value.trim()){lastNotice={text:'Enter a humidity, such as 85 %.',undo:false};renderDock();return;}
    waveEdit(()=>fn(f),next(f));};
  }
  host.querySelectorAll('[data-m3-moisture-no-temperature]').forEach(b=>b.onclick=()=>waveEdit(()=>setTemperatures(doc,'',''),'wave'));
  host.querySelectorAll('[data-m3-moisture-impermeable]').forEach(b=>b.onchange=()=>{
   try{const out=setImpermeable(doc,b.dataset.m3MoistureImpermeable,b.checked);commit(out.doc);lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();}
   catch(err){lastNotice={text:err.message,undo:false,refusal:true};renderDock();}});
  // the material axes and the orthotropic records
  host.querySelectorAll('[data-m3-orthotropic]').forEach(b=>b.onchange=()=>{
   try{const out=setOrthotropic(doc,b.dataset.m3Orthotropic,b.checked);commit(out.doc);lastNotice=out.notice?{text:out.notice,undo:true}:null;ctx.render();}
   catch(err){b.checked=!b.checked;lastNotice={text:err.message,undo:false,refusal:true};renderDock();}});
  host.querySelectorAll('[data-m3-axes]').forEach(f=>f.onsubmit=e=>{e.preventDefault();if(f.dataset.m3Axes&&unchangedForm(f))return;const el=f.elements,region=f.dataset.m3Axes||el.region.value;
   waveEdit(()=>setAxes(doc,region,el.axis_1.value,el.axis_2.value),selection);});
  host.querySelectorAll('[data-m3-turn]').forEach(f=>f.onsubmit=e=>{e.preventDefault();waveEdit(()=>setTurn(doc,f.elements.region.value,f.elements.angle.value),selection);});
  host.querySelectorAll('[data-m3-axes-remove]').forEach(b=>b.onclick=()=>{const r=b.dataset.m3AxesRemove;
   commit(removeAxes(doc,r));if(selection.startsWith('wave:axes:'))selection='wave';lastNotice={text:`${DW.axes} of ${r} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-moisture-remove]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3MoistureRemove,[what,name]=[key.slice(0,key.indexOf(':')),key.slice(key.indexOf(':')+1)];
   commit(setMoistureField(doc,key,''));selection='wave';lastNotice={text:`${({humidity:OW.prescribed,support:OW.support})[what]} on ${name} deleted; Undo restores it.`,undo:true};ctx.render();});
  const waveCoil=host.querySelector('[data-m3-wave-coil]');
  if(waveCoil)waveCoil.onsubmit=e=>{e.preventDefault();const el=waveCoil.elements,name=el.name.value.trim();
   waveEdit(()=>addCoil(doc,name,Object.fromEntries(['center','inner_radius','outer_radius','zmin','zmax','turns','current'].map(k=>[k,el[k].value]))),`wave:coil:${name}`);};
  const waveBc=host.querySelector('[data-m3-wave-bc]');
  if(waveBc)waveBc.onsubmit=e=>{e.preventDefault();const el=waveBc.elements,name=el.name.value.trim();
   waveEdit(()=>setCondition(doc,el.key.value,name,el.value.value),`wave:bc:${el.key.value}:${name}`);};
  const waveConv=host.querySelector('[data-m3-wave-convection]');
  if(waveConv)waveConv.onsubmit=e=>{e.preventDefault();const el=waveConv.elements,name=el.name.value.trim();
   waveEdit(()=>setConvection(doc,name,el.h.value,el.ambient.value),`wave:bc:convection:${name}`);};
  const waveConductor=host.querySelector('[data-m3-wave-conductor]');   // M2
  if(waveConductor)waveConductor.onsubmit=e=>{e.preventDefault();const el=waveConductor.elements,name=el.name.value.trim();
   waveEdit(()=>addConductor(doc,name,{region:el.region.value,terminals:el.terminals.value,current:el.current.value}),`wave:conductor:${name}`);};
  const waveSupport=host.querySelector('[data-m3-wave-support]');
  if(waveSupport)waveSupport.onsubmit=e=>{e.preventDefault();const el=waveSupport.elements,name=el.name.value.trim();
   waveEdit(()=>setPiezoSupport(doc,name,el.kind.value),`wave:support:${name}`);};
  const wavePotential=host.querySelector('[data-m3-wave-potential]');
  if(wavePotential)wavePotential.onsubmit=e=>{e.preventDefault();const el=wavePotential.elements,name=el.name.value.trim();
   waveEdit(()=>setElectrodePotential(doc,name,el.value.value),`wave:potential:${name}`);};
  const waveNarrow=host.querySelector('[data-m3-wave-narrow]');   // R12
  if(waveNarrow)waveNarrow.onsubmit=e=>{e.preventDefault();const el=waveNarrow.elements,name=el.region.value.trim();
   waveEdit(()=>setNarrowDuct(doc,name,{cross_section:el.cross_section.value,size:el.size.value,ambient_temperature:el.ambient.value}),`wave:narrow:${name}`);};
  const waveTraction=host.querySelector('[data-m3-wave-traction]');
  if(waveTraction)waveTraction.onsubmit=e=>{e.preventDefault();const el=waveTraction.elements,name=el.name.value.trim();
   waveEdit(()=>setTopologyTraction(doc,name,el.value.value),`wave:traction:${name}`);};
  const waveVelocity=host.querySelector('[data-m3-wave-velocity]');   // 3D flow
  if(waveVelocity)waveVelocity.onsubmit=e=>{e.preventDefault();const el=waveVelocity.elements,name=el.name.value.trim();
   waveEdit(()=>setFlowVelocity(doc,name,el.value.value),`wave:velocity:${name}`);};
  host.querySelector('[data-m3-flow-type]')?.addEventListener('change',e=>waveEdit(()=>setFlowType(doc,e.target.value),'wave'));
  for(const [attr,fn,what] of [['m3WaveUnvelocity',(d,k)=>setFlowVelocity(d,k,''),VW.prescribed_velocity],['m3WaveUnconductor',removeConductor,VW.conductor],['m3WaveUnsupport',(d,k)=>setPiezoSupport(d,k,''),VW.support],
   ['m3WaveUnpotential',(d,k)=>setElectrodePotential(d,k,''),VW.electric_potential],['m3WaveUnnarrow',removeNarrowDuct,VW.narrow_duct],
   ['m3WaveUntraction',(d,k)=>setTopologyTraction(d,k,''),VW.traction]])
   host.querySelectorAll(`[data-${attr.replace(/[A-Z]/g,c=>'-'+c.toLowerCase())}]`).forEach(b=>b.onclick=()=>{const key=b.dataset[attr];
    commit(fn(doc,key));selection='wave';lastNotice={text:`${what} ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-wave-uncoil]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3WaveUncoil;
   commit(removeCoil(doc,key));selection='wave';lastNotice={text:`${VW.coil} ${key} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelectorAll('[data-m3-wave-unbc]').forEach(b=>b.onclick=()=>{const key=b.dataset.m3WaveUnbc,name=b.dataset.m3WaveUnbcName;
   commit(removeCondition(doc,key,name));selection='wave';lastNotice={text:`${key.replace(/_/g,' ')} on ${name} deleted; Undo restores it.`,undo:true};ctx.render();});
  host.querySelector('[data-m3-wave-entry]')?.addEventListener('change',e=>{heat.mode.set(heat.shown,+e.target.value);heat.cut=null;heat.viewer?.setCut(null);heat.probe=null;ctx.render();document.getElementById('m3-mode')?.focus();});
  host.querySelector('[data-m3-keep-material]')?.addEventListener('click',()=>keepMaterial(heat.shown));
  host.querySelector('[data-m3-wave-field]')?.addEventListener('change',e=>{const r=heat.records[heat.shown];if(!r)return;
   heat.waveField.set(r.result,e.target.value);heat.cut=null;heat.viewer?.setCut(null);ctx.render();document.getElementById('m3-quantity')?.focus();});
  host.querySelectorAll('[data-m3-modes-csv]').forEach(b=>b.onclick=()=>{const i=heat.shown,r=heat.records[i];if(!r)return;
   if(b.dataset.m3ModesCsv==='frequencies')saveText(`run-${i+1}-frequencies.csv`,(isPrestressedRecord(r)?prestressedFrequenciesCsv:frequenciesCsv)(r));
   else saveText(`run-${i+1}-mode-${shownMode(i)}.csv`,(isPrestressedRecord(r)?prestressedShapeCsv:modeShapeCsv)(r,shownMode(i)));});
  host.querySelector('[data-m3-probe-all]')?.addEventListener('click',()=>{const f=host.querySelector('[data-m3-probe]');probeAt(['x','y','z'].map(a=>Number(f.elements[a].value)),'all');});
  host.querySelectorAll('[data-m3-cut-csv]').forEach(a=>a.onclick=e=>{e.preventDefault();saveCut();});
  const probe=host.querySelector('[data-m3-probe]');
  if(probe)probe.onsubmit=e=>{e.preventDefault();probeAt(['x','y','z'].map(a=>Number(probe.elements[a].value)));};
  host.querySelector('#m3-sel-add')?.addEventListener('click',()=>addPicked());
  host.querySelectorAll('[data-m3-sel-remove]').forEach(b=>b.onclick=()=>{
   const name=b.dataset.m3SelRemove,fixed=/^heat:fixed:(.+)$/.exec(selection),sel=/^selection:(.+)$/.exec(selection);
   try{
    if(fixed){const r=removeFaceFromFixed(doc,routeNow(),fixed[1],name);commit(r.doc);selection=`heat:fixed:${r.key}`;}
    else if(sel)commit(removeFromSelection(doc,sel[1],name));
    else return;
    lastNotice={text:`${name} removed; Undo restores it.`,undo:true};ctx.render();
   }catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();}
  });
  host.querySelectorAll('[data-m3-open-node]').forEach(b=>b.onclick=()=>choose(b.dataset.m3OpenNode));
  host.querySelectorAll('[data-m3-unselect]').forEach(b=>b.onclick=()=>{
   const locked=selectionLock(doc,b.dataset.m3Unselect)||deleteSelectionProblem(doc,b.dataset.m3Unselect);if(locked){lastNotice={text:locked,undo:false,error:true};renderDock();return;}
   // the mesh controls that select it go in the same edit (deletedSelectionText names their sizes)
   const text=deletedSelectionText(doc,b.dataset.m3Unselect),next=deleteSelection(doc,b.dataset.m3Unselect);
   if(selection===`selection:${b.dataset.m3Unselect}`)selection='form';      // Y6b-1: its node is gone
   commit(next);if(text){lastNotice={text,undo:true};ctx.render();}
  });
  // an Apply that the document took: commit() clears what was typed in its form
  host.querySelectorAll(VALUE_FORM).forEach(f=>{const submit=f.onsubmit;if(submit)f.onsubmit=e=>{applying=f;try{submit(e);}finally{applying=null;}};});
 }

 // ---- the 3D view, the faces list and Use for → New selection ----
 function ensureViewer(){
  if(!canvas3d){
   canvas3d=document.createElement('canvas');canvas3d.id='m3-canvas';canvas3d.tabIndex=0;
   canvas3d.setAttribute('aria-label','3D view. Arrow keys rotate, Shift with arrow keys pans, plus and minus zoom, F fits, 1 to 6 choose the axis views, 0 the isometric view.');
   viewer=new View3D(canvas3d,{onPick:f=>{face=f;renderNames();renderFaces();},onCamera:what=>{canvas3d.dataset.camera=what;}});
   cancelPull=bindFacePull(viewer,()=>pullMode&&!sketch&&mesh.pane==='geometry'&&!section&&!checking&&!refused&&lastGood&&viewer.view===lastGood?
    {document:doc,features:currentComponent().features,domain:check.domain,unit:currentComponent().length_unit}:null,
    text=>{const note=document.querySelector('#m3-pull-note');if(note)note.textContent=text;},saveSolid);
  }
  return viewer;
 }
 function graphics(host){
  const comp=doc.geometry.components[componentName(doc)];
  const why=meshReason({drafts:drafts.size,refused,check,running:!!mesh.job||!!heat.run},WORDS),block=emptyWorkspace()?'Extrude a solid to enable meshing.':why||'';
  const kept=keptRunFor(written(),heat.records),runWhy=runReason({drafts:drafts.size,refused,check,running:!!heat.run||!!mesh.job,doc,failure:heat.failure},WORDS);
  const onResult=mesh.pane==='result'&&heat.shown!==null&&!!heat.records[heat.shown]?.surface;
  const surfaceShown=onResult?resultSurface(heat.shown):null,frameWhy=onResult&&!surfaceShown?(isThermoRecord(heat.records[heat.shown])?thermoDrawn(heat.shown).why:heat.records[heat.shown].result===JOULE_RECORD?NO_JOULE_MAP:heat.records[heat.shown].result===STRESS_RECORD||recordKind(heat.records[heat.shown].result)===ELASTIC_RECORD?stressRecomputeText(heat.stressField):recordKind(heat.records[heat.shown].result)===MODES_RECORD||isPrestressedRecord(heat.records[heat.shown])?NO_MAP_TEXT:isExplicitRecord(heat.records[heat.shown])?XW.not_kept:isRotatingRecord(heat.records[heat.shown])?shapeWords(heat.records[heat.shown],rotatingState(heat.records[heat.shown]),waveFieldOf(heat.records[heat.shown]),shownMode(heat.shown)):isWaveRecord(heat.records[heat.shown])?VW.no_fields:isNonlinearRecord(heat.records[heat.shown])?nlRecomputeText(heat.records[heat.shown],nlDrawnField(heat.shown)):sliderState(heat.records[heat.shown],shownTime(heat.shown)).text):'';   // T1, J1
  const onMesh=!onResult&&mesh.pane==='mesh'&&!!mesh.view,stale=!!(mesh.view&&check?.mesh?.ok&&check.mesh.key!==mesh.view.key);
  const resultStale=onResult&&keptRunFor(written(),heat.records)!==heat.shown;
  const cutShown=onResult&&!!heat.cut&&heat.cut.run===heat.shown&&!!heat.live[heat.shown];
  cancelPull?.();
  host.innerHTML=`<div class="m3-head"><h2${(title===BLANK3D.title||CARDS3D.some(c=>c.title===title))?'':' translate="no"'}>${esc(title)}</h2><div class="m3-run">`+
   (mesh.job?`<button type="button" id="m3-mesh-cancel">Cancel meshing</button>`:`<button type="button" id="m3-mesh"${why?' disabled aria-describedby="m3-block"':''}>Mesh</button>`)+
   (heat.run?`<button type="button" id="m3-run-cancel">Cancel run</button>`:`<button type="button" id="m3-run"${runWhy&&kept<0?' disabled':''} aria-describedby="m3-run-why">Run</button>`)+
   `<small id="m3-block">${esc(block)}</small>`+
   `<small id="m3-run-why">${kept>=0&&!heat.run?`${esc(keptRunText(kept,heat.fresh))} <button type="button" data-m3-show-run="${kept}">Show Run ${kept+1}</button>`:esc(emptyWorkspace()?'':runWhy||'')}</small></div></div>`+
   meshJob()+runJob()+
   `<div class="sketch-tools"><a href="/workspace?card=blank-3d&amp;fresh=1&amp;lang=${document.documentElement.lang==='ko'?'ko':'en'}" target="_blank" rel="noopener" data-new-blank>New blank 3D model</a><a href="/workspace?card=cad-sketch&amp;fresh=1&amp;lang=${document.documentElement.lang==='ko'?'ko':'en'}" target="_blank" rel="noopener">Dimensioned sketch</a><a href="/workspace?card=cad-blank&amp;fresh=1&amp;lang=${document.documentElement.lang==='ko'?'ko':'en'}" target="_blank" rel="noopener">Blank CAD sketch</a>${sketchButton()}`+
   `<button type="button" data-pull-mode aria-pressed="${pullMode&&!sketch}"${!canSketch()||sketch||!comp.features.some(f=>f.type==='extrude'&&f.profile?.type==='polygon')?' disabled':''}>Push/pull face</button></div>`+
   (pullMode&&!sketch&&!onMesh&&!onResult?'<p id="m3-pull-note" role="status">Drag a face to move it. Drag empty space to rotate.</p>':'')+
   `<div class="m3-views" role="toolbar" aria-label="3D view">${['iso','+x','-x','+y','-y','+z','-z'].map(v=>`<button type="button" data-m3-view="${v}">${v==='iso'?'Iso':v.toUpperCase().replace('-','−')}</button>`).join('')}<button type="button" data-m3-fit>Fit</button>${regionsControl()}`+
   `<span class="m3-section"><label>Section <select id="m3-section-axis" aria-label="section plane"><option value="">none</option>${['x','y','z'].map(a=>`<option value="${a}"${section?.axis===a?' selected':''}>${a} =</option>`).join('')}</select></label>`+
   `<input id="m3-section-at" aria-label="section position" inputmode="decimal" value="${esc(section?.at??'')}"><span class="m3-unit" id="m3-section-unit">${esc(shownUnit(comp.length_unit))}</span><button type="button" id="m3-section-go">Apply</button>${layerSelect()}${cutShown?cutLink('m3-section-csv',SECTION_CUT_NAME):''}</span>`+
   `<span class="m3-pane" role="group" aria-label="Shown"><button type="button" data-m3-pane="geometry" aria-pressed="${!onMesh&&!onResult}">Geometry</button><button type="button" data-m3-pane="mesh" aria-pressed="${onMesh}"${mesh.view?'':' disabled title="Mesh first"'}>Mesh view</button>`+
   `<button type="button" data-m3-pane="result" aria-pressed="${onResult}"${heat.records.length?'':' disabled title="Run first"'}>Result</button></span></div>`+
   (onResult&&surfaceShown?isThermoRecord(heat.records[heat.shown])?thermoBar(surfaceShown):colourBar(isTransientRecord(heat.records[heat.shown])||surfaceShown.field?{surface:surfaceShown,values:null,
    result:heat.records[heat.shown].result,document:heat.records[heat.shown].document}:heat.records[heat.shown]):'')+(frameWhy?(frameWhy.en?sayBoth(frameWhy,'p','class="m3-notice" id="m3-frame-why"'):`<p class="m3-notice" id="m3-frame-why">${esc(frameWhy)}</p>`):'')+(cutShown?cutBar():'')+      // V8: the legends above the view, in sight
   (hidden.size?`<p class="m3-notice" id="m3-hidden-note">Hidden: ${esc([...hidden].join(', '))}. Faces shown where ${hidden.size===1?'it was are':'they were are'} interior.</p>`:'')+   // X2
   `<div class="m3-stage${refused&&!onMesh&&!onResult?' stale':''}${(onMesh&&stale)||resultStale?' stale':''}"><div id="m3-canvas-slot"></div>${refused&&lastGood&&!onMesh&&!onResult?'<p class="m3-last">Last shape that could be formed</p>':''}`+
   `${onMesh&&stale?'<p class="m3-last">Mesh of an earlier geometry; mesh again to update it</p>':''}${resultStale?`<p class="m3-last">Run ${heat.shown+1}: inputs changed since this run</p>`:''}</div>`+
   // Y6: the picked face's names and its Use for row first, then the Faces list
   `<section class="m3-names" id="m3-names" aria-live="polite"></section>`+
   `<section class="m3-faces"><h3 id="m3-faces-heading">Faces</h3><ul id="m3-faces" aria-labelledby="m3-faces-heading"></ul></section>`+
   `<p class="muted">Lengths in ${esc(shownUnit(comp.length_unit))}. A face's names say which surface of which feature it lies on.</p>`;
  host.querySelectorAll('.m3-ramp').forEach(ramp=>{ramp.style.background=ramp.dataset.ramp;});   // CSSOM, not an inline style attribute (CSP)
  const v=ensureViewer(),slot=host.querySelector('#m3-canvas-slot');
  // face ids are the current document's display ids; a mesh or run of an earlier geometry has its own, so
  // there neither the pick nor the lit faces are marked (and a pick there names no face of the current model)
  meshCurrent=meshIsCurrent(mesh.view,check);
  resultCurrent=onResult&&runIsCurrent(heat.records[heat.shown],doc);
  if(onResult){const rv=ensureResultViewer(),rec=heat.records[heat.shown];slot.append(heat.canvas);
   const src=isExplicitRecord(rec)?`${rec.run}:${exFieldOf(rec)}:${exShownTime(heat.shown)}:${heat.exScale}:${!!surfaceShown}`:isPrestressedRecord(rec)?`${rec.run}:${shownMode(heat.shown)}:${heat.preField}:${!!surfaceShown}`:isThermoRecord(rec)?`${rec.run}:${thermoField(heat.shown)}:${shownThermoTime(heat.shown)}:${heat.range}:${!!surfaceShown}`:isTransientRecord(rec)?`${rec.run}:${shownTime(heat.shown)}:${heat.range}:${!!surfaceShown}`:rec.result===JOULE_RECORD?`${rec.run}:${heat.quantity}:${!!surfaceShown}`:rec.result===STRESS_RECORD||recordKind(rec.result)===ELASTIC_RECORD?`${rec.run}:${heat.stressField}:${!!surfaceShown}`:recordKind(rec.result)===MODES_RECORD?`${rec.run}:${shownMode(heat.shown)}:${heat.modeField}:${!!surfaceShown}`:isNonlinearRecord(rec)?`${rec.run}:${nlDrawnField(heat.shown)}:${shownStep(heat.shown)}:${!!surfaceShown}`:isWaveRecord(rec)?`${rec.run}:${waveFieldOf(rec)}:${shownMode(heat.shown)}:${isRotatingRecord(rec)?rotatingState(rec).phase:''}:${!!surfaceShown}`:rec;
   const drawn=surfaceShown||(isRotatingRecord(rec)&&rec.surface?restSurface(rec):null);
   if(rv.source!==src&&(drawn||rv.source===null||rv.source===undefined)){rv.source=src;rv.setHidden([...hidden]);rv.load(drawn||rec.surface);rv.setCut(heat.cut&&heat.cut.run===heat.shown?heat.cut.answer:null);}rv.select(resultCurrent?face:null);}
  else if(onMesh){const mv=ensureMeshViewer();slot.append(mesh.canvas);if(mv.view!==mesh.view){mv.setHidden([...hidden]);mv.load(mesh.view);}mv.select(meshCurrent?face:null);}
  else if(sketch)mountSketch(slot,sketch,{domain:check?.domain??comp.domain,unit:shownUnit(comp.length_unit),
   materials:Object.keys(doc.materials||{}),features:comp.features,finish:solid=>saveSolid(comp.features.length,solid),
   cancel:()=>{sketch=null;ctx.render();}});
  else slot.append(canvas3d);
  if(sketch&&!onMesh&&!onResult){
   host.querySelector('.m3-views').hidden=true;
   for(const selector of ['.m3-names','.m3-faces'])host.querySelector(selector).hidden=true;
  }
  canvas3d.classList.toggle('pull-mode',pullMode&&!sketch);
  host.querySelector('[data-start-sketch]').onclick=startSketch;
  host.querySelector('[data-new-blank]').onclick=e=>{e.currentTarget.href='/workspace?card=blank-3d&fresh=1&lang='+document.documentElement.lang;};
  host.querySelector('[data-pull-mode]').onclick=()=>{pullMode=!pullMode||mesh.pane!=='geometry';section=null;mesh.pane='geometry';ctx.render();};
  if(lastGood){
   if(v.view!==lastGood){v.setHidden([...hidden]);v.load(lastGood,{keep:!!v.view});}
   v.select(face);
  }
  if(!onResult&&!onMesh&&lastGood)v.setSection(section,section?.outline||null);
  // Y6b-1: the faces the open node names (a fixed temperature or a selection), lit in every view
  const lit=litFaces();
  for(const [x,c,now] of [[v,canvas3d,true],[mesh.viewer,mesh.canvas,meshCurrent],[heat.viewer,heat.canvas,resultCurrent]]){
   const own=now?lit:[];x?.mark?.(own);if(c)c.dataset.highlight=own.join(',');}
  const active=()=>onResult?heat.viewer:onMesh?mesh.viewer:v;
  host.querySelectorAll('[data-m3-view]').forEach(b=>b.onclick=()=>active().setView(b.dataset.m3View));
  host.querySelector('[data-m3-fit]').onclick=()=>active().fit();
  const regionsBox=host.querySelector('#m3-regions');
  if(regionsBox){regionsBox.ontoggle=()=>{regionsOpen=regionsBox.open;};
   // Q4: Escape closes it and returns focus to its summary; a press outside it closes it (closeRegionsOutside)
   regionsBox.onkeydown=e=>{if(regionsKeyAction(e.key,regionsBox.open)==='close-and-focus'){e.preventDefault();e.stopPropagation();closeRegions(regionsBox);regionsBox.querySelector('summary')?.focus();}};
   if(!outsideBound){outsideBound=true;globalThis.document.addEventListener('pointerdown',closeRegionsOutside,true);}
   regionsBox.querySelectorAll('[data-m3-region]').forEach(b=>b.onchange=()=>showRegion(b.dataset.m3Region,b.checked));}
  host.querySelectorAll('[data-m3-pane]').forEach(b=>b.onclick=()=>{mesh.pane=b.dataset.m3Pane;ctx.render();document.querySelector(`[data-m3-pane="${mesh.pane}"]`)?.focus();});
  host.querySelector('#m3-mesh')?.addEventListener('click',()=>startMesh());
  host.querySelector('#m3-mesh-cancel')?.addEventListener('click',()=>cancelMesh());
  host.querySelector('#m3-run')?.addEventListener('click',()=>startRun());
  host.querySelector('#m3-run-cancel')?.addEventListener('click',()=>cancelRun());
  host.querySelector('#m3-run-confirm')?.addEventListener('click',()=>{const c=heat.confirm;heat.confirm=null;heat.status=null;if(c)startRun(c.document,c.replace,true);});
  host.querySelector('#m3-run-decline')?.addEventListener('click',()=>{heat.confirm=null;heat.status=null;lastNotice={text:'Solve not started; the mesh is kept.',undo:false};ctx.render();});
  host.querySelectorAll('[data-m3-show-run]').forEach(b=>b.onclick=()=>{selection=`run:${+b.dataset.m3ShowRun+1}`;showRun(+b.dataset.m3ShowRun);ctx.render();});
  host.querySelectorAll('[data-m3-cut-csv]').forEach(a=>a.onclick=e=>{e.preventDefault();saveCut();});
  // P1: a layer's middle sets z and the position, and applies the section as Apply does (view state, not saved)
  const layerPick=host.querySelector('#m3-section-layer');
  if(layerPick)layerPick.onchange=()=>{const v=layerPick.value;if(!v)return;
   host.querySelector('#m3-section-axis').value='z';host.querySelector('#m3-section-at').value=v;applySection('z',v);};
  host.querySelector('#m3-section-go').onclick=()=>applySection(host.querySelector('#m3-section-axis').value,host.querySelector('#m3-section-at').value);
  renderFaces();renderNames();
 }
 function ensureMeshViewer(){
  if(!mesh.canvas){
   mesh.canvas=document.createElement('canvas');mesh.canvas.id='m3-mesh-canvas';mesh.canvas.tabIndex=0;
   mesh.canvas.setAttribute('aria-label','Mesh view, coloured by region, with mesh edges. Arrow keys rotate, Shift with arrow keys pans, plus and minus zoom, F fits, 1 to 6 choose the axis views, 0 the isometric view.');
   mesh.viewer=new MeshView3D(mesh.canvas,{onPick:f=>{if(!meshCurrent)return;face=f;viewer?.select(f);renderNames();renderFaces();},onCamera:what=>{mesh.canvas.dataset.camera=what;}});
  }
  return mesh.viewer;
 }
 function ensureResultViewer(){
  if(!heat.canvas){
   heat.canvas=document.createElement('canvas');heat.canvas.id='m3-result-canvas';heat.canvas.tabIndex=0;
   heat.canvas.setAttribute('aria-label','Temperature of the run on the surfaces, blue at the minimum and red at the maximum. Arrow keys rotate, Shift with arrow keys pans, plus and minus zoom, F fits, 1 to 6 choose the axis views, 0 the isometric view. Clicking a surface probes the temperature there.');
   heat.viewer=new TemperatureView3D(heat.canvas,{onPick:picked=>{if(!resultCurrent)return;const f=heat.viewer.view?.faces?.[picked]?.of??picked;face=f;viewer?.select(f);renderNames();renderFaces();   // of: a contact's other side
    const hit=heat.viewer.lastHit;if(hit&&heat.live[heat.shown])probeAt(hit.point);},onCamera:what=>{heat.canvas.dataset.camera=what;}});
  }
  return heat.viewer;
 }
 // a kept record's values with the regions around its extreme nodes, when this server holds the run
 function withExtremes(values,ext){
  if(!ext)return values;
  const out={...values};
  for(const k of ['temperature_min','temperature_max'])if(ext[k]?.node===values[k]?.node)out[k]={...values[k],regions:ext[k].regions};
  return out;
 }
 function ramp(lo,hi,color=temperatureColor){
  return [0,0.25,0.5,0.75,1].map(u=>lo+(hi-lo)*u).map(t=>`rgb(${color(t,lo,hi).map(c=>Math.round(c*255)).join(',')})`).join(',');}
 /** U5: the cut's legend, over its own colour range. */
 function cutBar(){
  if(isThermoRecord(heat.records[heat.cut.run]))return thermoCutBar();
  const c=heat.cut.answer,lo=c.temperature_min.value,hi=c.temperature_max.value,text=cutLegend({...c,axis:heat.cut.axis,at:heat.cut.at},heat.records[heat.cut.run].surface.unit);
  return `<div class="m3-colourbar m3-cut-bar" id="m3-cut-bar" role="img" aria-label="${esc(text)} (blue to red)"><span class="m3-cb-title">${esc(text.slice(0,text.indexOf(':')))}</span><span>${esc(Number(lo.toPrecision(6))+cutUnit(c))}</span><span class="m3-ramp" data-ramp="linear-gradient(to right,${ramp(lo,hi,cutColor)})"></span><span>${esc(Number(hi.toPrecision(6))+cutUnit(c))}</span></div>`+
   (c.arrows?.count?`<p class="m3-cb-note" id="m3-cut-arrows">${esc(`Arrows: the in-plane velocity at ${c.arrows.count} points; the longest is ${Number(c.arrows.largest_in_plane.value.toPrecision(4))} m/s.`)}</p>`:'')+   // 3D flow
   `<p class="m3-cb-note" id="m3-cut-span">${esc(cutSpanText(c,heat.cut.axis,heat.cut.at,heat.records[heat.cut.run].surface.unit))}</p>`+      // Y4
   `<details class="m3-help" id="m3-cut-help"><summary>${esc(CUT_STEPS_SUMMARY)}</summary><p>${esc(CUT_STEPS_HELP)}</p></details>`;      // Q7
 }
 /** U5: the shown cut as CSV (the server's export, columns in metres), saved under the model's and the plane's name. */
 // Q5: the run page's link and the toolbar's download the same cut; each has its own accessible name
 const thermoCutQuery=()=>{const i=heat.cut?.run;return isThermoRecord(heat.records[i])?`&field=${thermoField(i)}${isThermoTimed(heat.records[i])?`&time=${shownThermoTime(i)}`:''}`:'';};
 function cutLink(id,name){const live=heat.live[heat.cut.run];
  return `<a${id?` id="${id}"`:''} data-m3-cut-csv aria-label="${esc(name)}" href="/api/model3d/runs/${esc(live)}/export/cut.csv?axis=${heat.cut.axis}&at=${encodeURIComponent(heat.cut.at)}${esc(cutQuery(heat.cut))}${thermoCutQuery()}">Cut (CSV)</a>`;}
 /** The cut's own time, field, mode and step, as the cut request gave them, for its CSV. */
 function cutQuery(c){return Object.entries(c.query||{}).map(([k,v])=>`&${k}=${encodeURIComponent(v)}`).join('');}
 async function saveCut(){
  const c=heat.cut;if(!c)return;const rec=heat.records[c.run],live=heat.live[c.run];
  const name=cutFileName(rec.document?.name??doc.name,c.axis,c.at,rec.surface.unit);
  try{const r=await fetch(`/api/model3d/runs/${encodeURIComponent(live)}/export/cut.csv?axis=${c.axis}&at=${encodeURIComponent(c.at)}${cutQuery(c)}${thermoCutQuery()}`);
   if(!r.ok){let t=`Cut (CSV) was not saved (HTTP ${r.status}).`;try{const a=await r.json();t=a.refused||(r.status===404&&a.detail===RUN_GONE?RUN_GONE:t);}catch{}throw new Error(t);}
   const url=URL.createObjectURL(await r.blob()),a=globalThis.document.createElement('a');a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);
   lastNotice={text:`Cut (CSV) saved as ${name}.`,undo:false};}
  catch(e){if(!runGone(c.run,live,e))lastNotice={text:e.message,undo:false,refusal:true};}
  renderDock();
 }
 /** U7: Regions in the view toolbar: a checkbox per region; unchecked hides it in every view (setHidden). */
 function regionsControl(){
  const rows=regionToggles(lastGood,hidden);if(!rows.length)return '';
  const n=rows.filter(r=>!r.shown).length;
  return `<details class="m3-regions" id="m3-regions"${regionsOpen?' open':''}><summary>${n?`Regions (${n} hidden)`:'Regions'}</summary><fieldset><legend>Shown regions</legend>`+
   rows.map(r=>`<label translate="no"><input type="checkbox" data-m3-region="${esc(r.name)}"${r.shown?' checked':''}> ${esc(r.name)}</label>`).join('')+`</fieldset></details>`;
 }
 function showRegion(name,shown){
  if(shown)hidden.delete(name);else hidden.add(name);
  for(const v of [viewer,mesh.viewer,heat.viewer])v?.setHidden([...hidden]);
  if(face!==null&&viewer&&viewer.selected===null){face=null;renderFaces();renderNames();}
  ctx.render();      // X2: the hidden-region line and the Regions count
  document.querySelector(`#m3-regions [data-m3-region="${CSS.escape(name)}"]`)?.focus();
 }
 function thermoBar(s){
  const w=colourWords(heat.records[heat.shown],s,heat.range),lo=s.temperature_min.value,hi=s.temperature_max.value,n=v=>`${Number(v.toPrecision(6))} ${w.unit}`,name=korean()?w.title.ko:w.title.en;
  return `<div class="m3-colourbar" role="img" aria-label="${esc(name)}: ${esc(n(lo))} – ${esc(n(hi))}">${sayBoth(w.title,'span','class="m3-cb-title"')}<span>${esc(n(lo))}</span><span class="m3-ramp" data-ramp="linear-gradient(to right,${ramp(lo,hi)})"></span><span>${esc(n(hi))}</span></div>`+
   sayBoth(w.span,'p','class="m3-cb-note" id="m3-surface-span"');
 }
 function thermoCutBar(){
  const c=heat.cut.answer,w=colourWords(heat.records[heat.cut.run],c,'time'),lo=c.temperature_min.value,hi=c.temperature_max.value,n=v=>`${Number(v.toPrecision(6))} ${w.unit}`;
  const where=` · ${heat.cut.axis} = ${heat.cut.at} ${shownUnit(heat.records[heat.cut.run].surface.unit)}`;
  return `<div class="m3-colourbar m3-cut-bar" id="m3-cut-bar">${sayBoth({en:w.title.en+where,ko:w.title.ko+where},'span','class="m3-cb-title"')}<span>${esc(n(lo))}</span><span class="m3-ramp" data-ramp="linear-gradient(to right,${ramp(lo,hi)})"></span><span>${esc(n(hi))}</span></div>`;
 }
 function colourBar(rec){
  const s=rec.surface,lo=s.temperature_min.value,hi=s.temperature_max.value,css=ramp(lo,hi);     // Y4: the one map, as the cut's
  const {title,unit:un,quantity:q}=legendOf(rec,s.field);   // J1, S1, N1, X1: the quantity shown (workspace-model3d-legend.mjs)
  // the Korean title of such a quantity says that it is relative
  const inKorean=x=>`${Number(x.toPrecision(6))}${un==='relative'?'':` ${un}`}`,ko=(x,end='')=>q?.titleKo?` data-cad-ko="${esc(inKorean(x)+end)}"`:'';
  return `<div class="m3-colourbar" role="img" aria-label="${q?.titleKo&&korean()?`${esc(q.titleKo)}: ${inKorean(lo)}(파랑) – ${inKorean(hi)}(빨강)`:`${title} from ${Number(lo.toPrecision(6))} ${un} (blue) to ${Number(hi.toPrecision(6))} ${un} (red)`}"><span class="m3-cb-title"${q?.titleKo?` data-cad-ko="${esc(q.titleKo)}"`:''}>${title}</span><span${ko(lo)}>${Number(lo.toPrecision(6))} ${un}</span><span class="m3-ramp" data-ramp="linear-gradient(to right,${css})"></span><span${ko(hi,' (표면)')}>${Number(hi.toPrecision(6))} ${un} ${SURFACE_END}</span></div>`+
   `<p class="m3-cb-note" id="m3-surface-span">${esc(s.field?'Colours span the surface.':rec.values?surfaceSpanText(s,withExtremes(rec.values,heat.live[heat.shown]&&heat.liveValues.get(heat.live[heat.shown]))):heat.range==='run'?'Colours span the whole run (every time).':'Colours span this time.')}</p>`;
 }
 // P1: the layers' middles beside the Section box (only for a model with a layers feature)
 function layerSelect(){
  if(!hasLayers(doc))return '';
  return layerSelectHtml(refused?[]:layerMiddles(doc,check),refused?'refused':check?'checked':'checking');
 }
 async function applySection(axis,raw){
  const at=Number(raw);
  if(!axis){section=null;heat.cut=null;heat.viewer?.setCut(null);ctx.render();return;}
  if(raw===''||!Number.isFinite(at)){lastNotice={text:'Enter the section position as a number in the component\'s unit.',undo:false};renderDock();return;}
  // P10: a section the server refuses is not applied: the drawn one stays, and Messages carries its words
  let answer;try{answer=await current(ctx.request('/api/model3d/section',{doc:written(),component:componentName(doc),axis,at}));}catch(e){answer=e instanceof Error?e:new Error(String(e));}
  const next=sectionAnswer(section,{axis,at},answer);
  if(next.notice!==null){section=next.section;lastNotice={text:next.notice,undo:false};ctx.render();return;}
  section=next.section;
  if(mesh.pane==='result'&&heat.shown!==null&&heat.live[heat.shown]){
   const i=heat.shown,id=heat.live[i];
   const thermo=isThermoRecord(heat.records[i]);
   const timed=thermo?{field:thermoField(i),...(isThermoTimed(heat.records[i])?{time:shownThermoTime(i)}:{})}:isTransientRecord(heat.records[i])?{time:shownTime(i)}:{};     // T1: the cut at the shown time
   const joule=isExplicitRecord(heat.records[i])?{field:exFieldOf(heat.records[i]),time:exShownTime(i)}:   // X1: the field and the output time shown
    isPrestressedRecord(heat.records[i])?{field:heat.preField,mode:shownMode(i)}:heat.records[i].result===JOULE_RECORD&&heat.quantity!=='temperature'?{field:heat.quantity}:
    heat.records[i].result===STRESS_RECORD&&heat.stressField!=='temperature'?{field:heat.stressField}:
    recordKind(heat.records[i].result)===ELASTIC_RECORD?{field:heat.stressField==='temperature'?'von_mises_stress':heat.stressField}:
    recordKind(heat.records[i].result)===MODES_RECORD?{field:heat.modeField,mode:shownMode(i)}:
    isNonlinearRecord(heat.records[i])?{field:nlDrawnField(i),...(isSteppedRecord(heat.records[i])?{step:shownStep(i)}:{})}:
    isWaveRecord(heat.records[i])?{field:waveFieldOf(heat.records[i]),...(menuOf(heat.records[i]).length?{mode:shownMode(i)}:{})}:{};   // J1, S1, E1, M1, N1, W1: the quantity's cut
   const asCut=thermo?thermoCut:isPrestressedRecord(heat.records[i])?prestressedCut:isWaveRecord(heat.records[i])?(a=>waveCut(a,heat.records[i])):isNonlinearRecord(heat.records[i])?(a=>nonlinearCut(a,heat.records[i])):heat.records[i].result===STRESS_RECORD?stressCut:recordKind(heat.records[i].result)===ELASTIC_RECORD?structureCut:recordKind(heat.records[i].result)===MODES_RECORD?modesCut:fieldCut;
   try{const cut=asCut(await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/cut`,{axis,at,...timed,...joule}),()=>heat.shown===i));
    heat.cut={run:heat.shown,axis,at,answer:withCutUnit(cut,heat.records[i]),query:{...timed,...joule}};heat.viewer?.setCut(cut);   // the CSV asks for the same cut
    lastNotice={text:`Cut ${axis} = ${at} ${shownUnit(heat.records[heat.shown].surface.unit)}: ${Number(cut.temperature_min.value.toPrecision(6))}–${Number(cut.temperature_max.value.toPrecision(6))} ${heat.cut.answer.temperature_min.unit}.`,undo:false};
    if(thermo)lastNotice.ko=lastNotice.text.replace('Cut ','단면 ');}
   catch(e){if(!runGone(i,id,e))lastNotice={text:e.message,undo:false,refusal:true};}
  }else if(mesh.pane==='result'&&heat.shown!==null)lastNotice={text:'Recompute this run to cut, probe or export CSV.',undo:false};
  ctx.render();
 }
 // ---- the run: start, poll, cancel, keep the record ----
 // A run or mesh is followed however slowly the server answers; after 15 s without an answer the page says so and may be left
 // (workspace-patience.mjs). A refusal or a broken connection is an answer.
 const patience={unanswered:0};
 const silence=()=>{lastNotice={text:SILENT_TEXT,undo:false};ctx.render();};
 const patiently=(question,here,options={})=>ask(question,patience,{here,silent:silence,heard:()=>{if(lastNotice?.text===SILENT_TEXT)lastNotice=null;ctx.render();},...options});
 const RUN_STEPS=[['mesh','Meshing'],['solve','Solving'],['done','Done']];
 function runJob(){
  const s=heat.status;if(!s)return '';
  const ask=runStatus(s.status).ask&&heat.confirm;   // 3D flow: a long solve asks once; the mesh is kept
  if(ask&&JSON.stringify(heat.confirm.document)!==JSON.stringify(doc))   // edited since
   return `<div class="m3-mesh-job m3-run-job" aria-live="polite"><p id="m3-run-progress">The model changed since the estimate; Run again for a new one.</p></div>`;
  if(ask)
   return `<div class="m3-mesh-job m3-run-job" role="group" aria-labelledby="m3-run-progress"><p id="m3-run-progress">${esc(runProgress(s))}</p>`+
    `<div class="m3-actions"><button type="button" id="m3-run-confirm">Solve</button><button type="button" id="m3-run-decline">Not now</button></div></div>`;
  const row=runStatus(s.status),finished=row.record;     // done or stopped: every step reached
  const steps=row.stopped?[...RUN_STEPS.slice(0,2),['done',NW.stopped]]:RUN_STEPS;
  const check=s.status==='done'&&heat.attention;      // a run with something to check is finished, not done
  const at=steps.findIndex(([k])=>k===(finished?'done':s.step));
  const finite=nonlinearOf(heat.run?.document??doc)?.type===FINITE;
  return `<div class="m3-mesh-job m3-run-job${row.stopped?' m3-run-stopped':''}${check?' attention':''}" aria-live="polite"><p id="m3-run-progress"${s.longer_than_estimate?' class="longer"':''}>${esc(row.stopped&&s.stopped_text?s.stopped_text:check?'Finished':runProgress(s))}</p>`+
   (row.poll||finished?`<ol id="m3-run-steps">${steps.map(([k,l],i)=>`<li class="${finished||i<at?'done':i===at?'current':'todo'}"${i===at&&row.poll?' aria-current="step"':''}>${esc(check&&k==='done'?'Finished':l)}</li>`).join('')}</ol>`:'')+
   (row.poll&&finite?`<p class="muted" id="m3-run-cancel-note">${esc(NW.cancel_note)}</p>`:'')+`</div>`;
 }
 /** A server's answer for the document (and the shown run, `still`) it was asked for: when another document was opened
  * meanwhile it never arrives, neither as an answer nor as a refusal. */
 const current=(reply,still=()=>true)=>{const epoch=heat.epoch,here=()=>heat.epoch===epoch&&still();
  return new Promise((ok,no)=>{reply.then(a=>{if(here())ok(a);},e=>{if(here())no(e);});});};
 /** Another document is opened, or the page is left: what a run that is still being answered brings belongs to neither. */
 function stopRun(){
  heat.epoch=(heat.epoch||0)+1;heat.starting=false;patience.unanswered=0;clearTimeout(heat.timer);heat.timer=null;
  const run=heat.run;heat.run=null;
  if(run)ctx.request(`/api/model3d/runs/${encodeURIComponent(run.id)}/cancel`,{}).catch(()=>{});
 }
 function showRun(i){heat.shown=i;mesh.pane='result';if(heat.cut&&heat.cut.run!==i)heat.cut=null;heat.probe=null;
  // Z1 across tabs: ask whether the server still holds the shown run, so its actions are not offered when they would 404
  const id=heat.live[i];if(id)ctx.get(`/api/model3d/runs/${encodeURIComponent(id)}`).catch(e=>{if(runGone(i,id,e))ctx.render();});
 }
 /** A 404 for record i's run id: the record is no longer live, offers Recompute, and Messages says why. */
 function runGone(i,id,error){
  const r=afterRunAnswer(heat.live,i,id,error);if(!r.gone)return false;
  heat.live=r.live;heat.gone.add(heat.records[i]);
  if(heat.cut?.run===i){heat.cut=null;heat.viewer?.setCut(null);}
  if(heat.shown===i)heat.probe=null;
  lastNotice={text:runGoneText(i+1),undo:false};return true;
 }
 async function startRun(document=null,replace=null,confirmed=false){
  const target=document||written();
  if(heat.run||heat.starting)return;
  heat.confirm=null;
  if(!document){
   // text typed in a form with a button of its own and not applied stops the run with its name (the page's other values
   // are written as they change)
   const typed=typedStop();
   if(typed){lastNotice={text:(korean()?'실행하지 않음: ':'Not run: ')+typed,undo:false};renderDock();return;}
   const kept=keptRunFor(written(),heat.records);
   if(kept>=0){selection=`run:${kept+1}`;showRun(kept);ctx.render();return;}
   if(runReason({drafts:drafts.size,refused,check,running:!!mesh.job,doc,failure:heat.failure},WORDS))return;
  }
  let body;const epoch=heat.epoch;heat.starting=true;      // a second press before the server names the run starts none
  try{body=await patiently(()=>ctx.request('/api/model3d/run',{doc:target,component:componentName(target),...(confirmed?{confirmed:true}:{})}),()=>heat.epoch===epoch);}
  catch(e){if(heat.epoch!==epoch)return;heat.starting=false;heat.failure={document:plainly(JSON.parse(JSON.stringify(target))),message:e.message};lastNotice={text:'Run not started: '+e.message,undo:false};ctx.render();return;}
  if(heat.epoch!==epoch){ctx.request(`/api/model3d/runs/${encodeURIComponent(body.run)}/cancel`,{}).catch(()=>{});return;}   // it was not named yet when stopRun ran
  heat.starting=false;heat.run={id:body.run,document:JSON.parse(JSON.stringify(target)),replace};heat.failure=null;
  heat.status={status:'running',step:body.reused?'solve':'mesh',elapsed_s:0,expected_s:body.estimate.seconds};
  ctx.render();pollRun(body.run);if(document===null||confirmed)focusAfterAnswer(globalThis.document.getElementById('m3-run-cancel'));
 }
 function pollRun(id){
  clearTimeout(heat.timer);
  heat.timer=setTimeout(async()=>{
   if(heat.run?.id!==id)return;
   let s;
   try{s=await patiently(()=>ctx.get(`/api/model3d/runs/${encodeURIComponent(id)}`),()=>heat.run?.id===id,{again:true});}
   catch(e){if(heat.run?.id===id){heat.run=null;lastNotice={text:'Lost the run: '+e.message,undo:false};ctx.render();}return;}
   if(heat.run?.id!==id)return;
   heat.status=s;
   const row=runStatus(s.status);      // the page's column of RUN_STATUSES (ST): an unknown status is an error
   if(row.poll){const box=globalThis.document.querySelector('.m3-run-job');if(box)box.outerHTML=runJob();else if(shown)ctx.render();pollRun(id);return;}
   if(row.record){await runDone(id);return;}
   const run=heat.run;heat.run=null;
   if(row.failure){heat.failure={document:plainly(run.document),message:s.error?.message||'unknown error',code:s.error?.code??null,path:s.error?.path??null};lastNotice=stoppedBanner(s.error)?{text:stoppedBanner(s.error),undo:false,stop:true}:null;}   // X1: a stopped explicit run keeps nothing
   else if(row.ask){heat.confirm={document:run.document,replace:run.replace};lastNotice={text:s.error?.message||'',undo:false};
    ctx.render();globalThis.document.getElementById('m3-run-confirm')?.focus();return;}
   else lastNotice={text:runProgress(s),undo:false};
   ctx.render();
  },400);
 }
 async function runDone(id){
  let record;const epoch=heat.epoch;
  try{record=await patiently(()=>ctx.get(`/api/model3d/runs/${encodeURIComponent(id)}/record?maps=kept`),()=>heat.epoch===epoch);}
  catch(e){if(heat.run?.id!==id)return;heat.run=null;lastNotice={text:'The run could not be read: '+e.message,undo:false};ctx.render();return;}
  if(heat.run?.id!==id)return;
  const run=heat.run;heat.run=null;
  let i;
  // the regions around Tmax's and Tmin's nodes of this live run (/extremes), beside its stored record
  if(!isTransientRecord(record)&&!isSolidRecord(record)&&!isThermoRecord(record))try{heat.liveValues.set(id,await ctx.get(`/api/model3d/runs/${encodeURIComponent(id)}/extremes`));}catch{}
  if(heat.epoch!==epoch)return;
  if(run.replace!==null&&heat.records[run.replace]){i=run.replace;heat.records[i]=record;heat.live[i]=id;}
  else{heat.records.push(record);heat.live.push(id);
   while(heat.records.length>MAX_RUNS){heat.records.shift();heat.live.shift();}
   i=heat.records.length-1;}
  heat.attention=isRotatingRecord(record)?rotatingAttention(record).length>0:isPrestressedRecord(record)&&(record.warnings??[]).length>0;   // its steps are not drawn green then
  heat.fresh=i;selection=`run:${i+1}`;showRun(i);heat.time.delete(i);heat.exTime.delete(i);heat.mode.delete(i);heat.step.delete(i);heat.curve.delete(i);
  const st=stoppedOf(record);
  if(st&&heat.status)heat.status={...heat.status,stopped_text:`Run ${i+1}: ${stoppedText(st)}`};
  const told=isThermoRecord(record)?thermoCompleteText(i+1,record):null;
  lastNotice=told?{text:told.en,ko:told.ko,undo:false}:{text:st?`Run ${i+1}: ${stoppedText(st)}. ${NW.stopped_note}`:isSolidRecord(record)?solidCompleteText(i,record):isTransientRecord(record)?transientCompleteText(i,record):runCompleteText(i,withExtremes(record.values,heat.liveValues.get(id))),undo:false};
  ctx.onHistory();ctx.render();
 }
 async function cancelRun(){
  const run=heat.run;if(!run)return;
  clearTimeout(heat.timer);
  let body;
  try{body=await patiently(()=>ctx.request(`/api/model3d/runs/${encodeURIComponent(run.id)}/cancel`,{}),()=>heat.run?.id===run.id,{after:1,silent:()=>{silence();pollRun(run.id);}});}
  catch(e){if(heat.run?.id!==run.id)return;lastNotice={text:'Cancel was refused: '+e.message,undo:false};ctx.render();pollRun(run.id);return;}
  if(heat.run?.id!==run.id)return;
  if(body.cancelled===false&&runStatus(body.status).record){await runDone(run.id);return;}   // done or stopped meanwhile
  if(body.cancelled===false){pollRun(run.id);return;}
  heat.run=null;heat.status={status:'cancelled'};lastNotice={text:body.message||'Run cancelled; nothing kept.',undo:false};
  ctx.render();focusAfterAnswer(globalThis.document.getElementById('m3-run'));
 }
 async function probeAt(point,when=null){
  const i=heat.shown,id=heat.live[i];if(i===null||!id)return;
  const u=shownUnit(heat.records[i].surface.unit);
  if(isExplicitRecord(heat.records[i])){    // X1: u and v at the shown output time, or over every output time
   try{const a=await ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point,time:when==='all'?'all':exShownTime(i)});
    heat.probe=a.ok===false?{point,text:a.refused}:{point,series:when==='all'?a:null,text:exProbeText(a,u,outputTimes(heat.records[i]))};}
   catch(e){heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  if(isThermoRecord(heat.records[i])){       // T, V and, steady, |J| and |q| at the point
   try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point,...(isThermoTimed(heat.records[i])?{time:shownThermoTime(i)}:{})}),()=>heat.shown===i);
    const said=a.ok===false?null:thermoProbeText(a,u);heat.probe={point,text:said?said.en:a.refused,ko:said?.ko};}
   catch(e){if(!runGone(i,id,e))heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  if(isSolidRecord(heat.records[i])){    // E1, M1: u and the stress, or the mode's shape, at the point
   const pre=isPrestressedRecord(heat.records[i])?heat.records[i]:null,modes=!!pre||recordKind(heat.records[i].result)===MODES_RECORD,mode=shownMode(i),nl=isNonlinearRecord(heat.records[i]),wave=isWaveRecord(heat.records[i]);
   const body=modes||(wave&&menuOf(heat.records[i]).length)?{point,mode:shownMode(i)}:nl&&isSteppedRecord(heat.records[i])?{point,step:shownStep(i)}:{point};   // N1: at the shown step
   try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,body),()=>heat.shown===i&&(!pre||shownMode(i)===mode));
    heat.probe={point,text:a.ok===false?a.refused:pre?prestressedProbeText(pre,a,u):wave?waveProbeText(a,u):modes?modesProbeText(a,u):nl?nonlinearProbeText(a,u):structureProbeText(a,u),...(a.ok!==false&&isRotatingRecord(heat.records[i])?{ko:rotatingProbeTextKo(a,u)}:{})};}
   catch(e){heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  if(heat.records[i].result===STRESS_RECORD){    // S1: T, u and the tetrahedron's stress at the point
   try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point}),()=>heat.shown===i);heat.probe={point,text:a.ok===false?a.refused:stressProbeText(a,u)};}
   catch(e){heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  if(heat.records[i].result===JOULE_RECORD){     // J1: T, V and J at the point
   try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point}),()=>heat.shown===i);heat.probe={point,text:a.ok===false?a.refused:jouleProbeText(a,u)};}
   catch(e){heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  if(isTransientRecord(heat.records[i])){       // T1: at the shown time, or over every time
   try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point,time:when==='all'?'all':shownTime(i)}),()=>heat.shown===i);
    heat.probe=a.ok===false?{point,text:a.refused}:when==='all'?{point,series:a,text:probeSeriesText(a,heat.records[i].surface.unit)}:
     {point,text:`T = ${Number(a.temperature.value.toPrecision(6))} K at (${point.map(x=>Number(Number(x).toPrecision(4))).join(', ')}) ${u}, in ${a.region}, t = ${showTime(a.time.value,recordTimes(heat.records[i]))}.`};}
   catch(e){heat.probe={point,text:e.message};}
   ctx.render();return;
  }
  try{const a=await current(ctx.request(`/api/model3d/runs/${encodeURIComponent(id)}/probe`,{point}),()=>heat.shown===i);
   heat.probe={point,text:a.ok===false?a.refused:`T = ${Number(a.temperature.value.toPrecision(6))} K at (${point.map(x=>Number(Number(x).toPrecision(4))).join(', ')}) ${u}, in ${a.region}.`};}
  catch(e){if(!runGone(i,id,e))heat.probe={point,text:e.message};}
  ctx.render();
 }
 /** Keep a periodic cell's run as a material (Materials of any 3D document this tab opens); the server refuses a cell that
  * gives none in the command line's words. */
 async function keepMaterial(i){
  const live=heat.live[i];if(!live)return;
  keepProblem={run:live,text:''};
  try{ctx.kept.keep(await current(ctx.get(`/api/model3d/runs/${encodeURIComponent(live)}/material`)));ctx.notice(KEPT);}
  catch(e){if(!runGone(i,live,e))keepProblem={run:live,text:e.message};}
  if(shown)ctx.render();
 }
 function runAction(act){
  const i=heat.shown,rec=heat.records[i];if(!rec)return;
  if(act==='inputs'){commit(JSON.parse(JSON.stringify(rec.document)));lastNotice={text:`The model now has Run ${i+1}'s inputs; Undo restores the earlier ones.`,undo:true};ctx.render();return;}
  if(act==='recompute'){startRun(rec.document,i);return;}
  if(act==='json'){const url=URL.createObjectURL(new Blob([JSON.stringify(rec,null,1)],{type:'application/json'}));
   const a=globalThis.document.createElement('a');a.href=url;a.download=`run-${i+1}.json`;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
 }
 // ---- slice C's mesh job: start, poll, cancel, the result ----
 function meshJob(){
  const s=mesh.status;if(!s)return '';
  // Y2: while the mesh is refused the header says so, not a stale Ready or Meshing line
  if(!mesh.job&&(refused||meshRefusal(check)))return `<div class="m3-mesh-job" aria-live="polite"><p id="m3-mesh-progress">${esc(MESH_REFUSED_STATUS)}</p></div>`;
  const steps=stepList(s).map(t=>t.key==='meshing'?{...t,label:meshingLabel(s)}:t);
  const line=progressText(s).replace(/^Meshing \(expected [^)]*\)/,meshingLabel(s));
  return `<div class="m3-mesh-job" aria-live="polite"><p id="m3-mesh-progress"${longer(s)?' class="longer"':''}>${esc(line)}</p>`+
   (s.status==='cancelled'?'':`<ol id="m3-mesh-steps">${steps.map(t=>`<li class="${t.state}"${t.state==='current'?' aria-current="step"':''}>${esc(t.label)}</li>`).join('')}</ol>`)+`</div>`;
 }
 function stopJob(){
  mesh.epoch=(mesh.epoch||0)+1;mesh.starting=false;
  clearTimeout(mesh.timer);mesh.timer=null;
  const job=mesh.job;mesh.job=null;
  if(job)ctx.request(`/api/model3d/jobs/${encodeURIComponent(job)}/cancel`,{}).catch(()=>{});
 }
 /** V11: the ribbon's Run: as the header's Run when it is allowed (or a kept run answers), else the header's reason in Messages. */
 function runFromRibbon(){
  if(heat.run)return;
  const why=runReason({drafts:drafts.size,refused,check,running:!!mesh.job,doc,failure:heat.failure},WORDS);
  if(why&&keptRunFor(written(),heat.records)<0){lastNotice={text:why,undo:false};renderDock();return;}
  startRun();
 }
 /** U8: the ribbon's Mesh in a 3D model meshes when Mesh is allowed; otherwise Messages gives the header's reason. */
 function meshFromRibbon(){
  const why=meshReason({drafts:drafts.size,refused,check,running:!!mesh.job||!!heat.run},WORDS);
  if(!why){startMesh();return;}
  lastNotice={text:why,undo:false};renderDock();
 }
 async function startMesh(){
  if(mesh.job||mesh.starting||meshReason({drafts:drafts.size,refused,check},WORDS))return;
  let body;const epoch=mesh.epoch;mesh.starting=true;
  try{body=await patiently(()=>ctx.request('/api/model3d/mesh',{doc:written(),component:componentName(doc)}),()=>mesh.epoch===epoch);}
  catch(e){if(mesh.epoch!==epoch)return;mesh.starting=false;lastNotice={text:'Mesh not started: '+e.message,undo:false};ctx.render();return;}
  if(mesh.epoch!==epoch){ctx.request(`/api/model3d/jobs/${encodeURIComponent(body.job)}/cancel`,{}).catch(()=>{});return;}   // another document was opened first, as in startRun
  mesh.starting=false;mesh.job=body.job;
  if(body.status==='done'){await meshDone(body.job,{status:'done',step:'ready',reused:true,expected_s:body.estimate.seconds,elapsed_s:0});return;}
  mesh.status={status:'running',step:'forming',expected_s:body.estimate.seconds,elapsed_s:0};
  ctx.render();poll(body.job);
  document.getElementById('m3-mesh-cancel')?.focus();
 }
 function poll(job){
  clearTimeout(mesh.timer);
  mesh.timer=setTimeout(async()=>{
   if(mesh.job!==job)return;
   let s;
   try{s=await patiently(()=>ctx.get(`/api/model3d/jobs/${encodeURIComponent(job)}`),()=>mesh.job===job,{again:true});}
   catch(e){if(mesh.job===job){mesh.job=null;lastNotice={text:'Lost the mesh job: '+e.message,undo:false};ctx.render();}return;}
   if(mesh.job!==job)return;
   mesh.status=s;
   if(s.status==='running'){updateJob();poll(job);return;}
   if(s.status==='done'){await meshDone(job,s);return;}
   mesh.job=null;lastNotice={text:progressText(s),undo:false};ctx.render();
  },400);
 }
 // a running job's progress changes in place (focus stays on Cancel meshing)
 function updateJob(){
  const box=document.querySelector('.m3-mesh-job');
  if(!box){if(shown)ctx.render();return;}
  box.outerHTML=meshJob();
 }
 async function meshDone(job,s){
  let view;const epoch=mesh.epoch;
  try{view=await patiently(()=>ctx.get(`/api/model3d/jobs/${encodeURIComponent(job)}/result`),()=>mesh.epoch===epoch);}
  catch(e){if(mesh.job!==job)return;mesh.job=null;lastNotice={text:'The mesh could not be read: '+e.message,undo:false};ctx.render();return;}
  if(mesh.job!==job)return;
  mesh.job=null;mesh.status=s;mesh.view=view;mesh.pane='mesh';
  heat.status=null;      // V7: the last run's status line belongs to the earlier mesh
  lastNotice={text:meshDoneText(view,s),undo:false};
  ctx.render();
  if(explicitOf(doc))runCheck();      // X1: the check's run part gives the kind's cost on the mesh now kept
 }
 async function cancelMesh(){
  const job=mesh.job;if(!job)return;
  clearTimeout(mesh.timer);
  let body;
  try{body=await patiently(()=>ctx.request(`/api/model3d/jobs/${encodeURIComponent(job)}/cancel`,{}),()=>mesh.job===job,{after:1,silent:()=>{silence();poll(job);}});}
  catch(e){if(mesh.job!==job)return;lastNotice={text:'Cancel was refused: '+e.message,undo:false};ctx.render();poll(job);return;}
  if(mesh.job!==job)return;
  if(body.cancelled===false&&body.status==='done'){await meshDone(job,{status:'done',step:'ready',expected_s:0,elapsed_s:0});return;}
  if(body.cancelled===false){poll(job);return;}
  mesh.job=null;mesh.status={status:'cancelled'};lastNotice={text:CANCELLED,undo:false};
  ctx.render();document.getElementById('m3-mesh')?.focus();
 }
 function renderFaces(){
  const list=document.getElementById('m3-faces');if(!list||!lastGood)return;
  const had=document.activeElement?.closest?.('#m3-faces')?document.activeElement.dataset.face:null;
  list.innerHTML=lastGood.faces.map(f=>`<li tabindex="0" data-face="${f.id}" aria-label="face ${f.id}: ${esc(f.names.join(', '))}"${face===f.id?' class="active" aria-current="true"':''}><code data-face-label>face ${f.id}</code><small translate="no">${esc(f.names.join(' '))}</small></li>`).join('');
  list.querySelectorAll('li').forEach(li=>{
   const pick=()=>{face=face===+li.dataset.face?null:+li.dataset.face;viewer?.select(face);renderFaces();renderNames();list.querySelector(`[data-face="${li.dataset.face}"]`)?.focus();};
   li.onclick=pick;li.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();pick();}};
  });
  if(had!==null)list.querySelector(`[data-face="${had}"]`)?.focus();
 }
 /** Y6: the face picked in the view or the Faces list, or null. */
 function pickedFace(){return face===null||!lastGood?null:lastGood.faces[face]||null;}
 // Q3: the names that select only this face first, in bold; the names other faces share after them,
 // each with the faces it also selects
 function namesLists(view,f){
  const {own,shared}=namesPanel(view,f);
  return (own.length?`<p class="m3-names-head">${esc(OWN_NAMES_HEAD)}</p><ul id="m3-names-own">${own.map(n=>`<li><strong><code>${esc(n)}</code></strong></li>`).join('')}</ul>`
   :`<p class="muted" id="m3-names-own-none">${esc(NO_OWN_NAME)}</p>`)+
   (shared.length?`<p class="m3-names-head">${esc(SHARED_NAMES_HEAD)}</p><ul id="m3-names-shared">${shared.map(([n,scope])=>`<li><code>${esc(n)}</code> <small class="m3-name-scope">${esc(scope)}</small></li>`).join('')}</ul>`:'');
 }
 function renderNames(){
  const box=document.getElementById('m3-names');if(!box)return;
  const f=face===null||!lastGood?null:lastGood.faces[face];
  // Y6: a pick while the Heat transfer page is shown enables its "Use picked face"
  const from=document.getElementById('m3-fixed-from-face');
  if(from&&from.disabled===!!f){from.disabled=!f;document.getElementById('m3-fixed-from-face-why').textContent=f?'':'Pick a face in the view first.';}
  const add=document.getElementById('m3-sel-add');      // Y6b: and the open feature's Add picked face
  if(add&&add.disabled===!!f){add.disabled=!f;document.getElementById('m3-sel-add-why').textContent=f?'':'Pick a face in the view first.';}
  box.dataset.face=f?String(f.id):'';
  if(!f){box.innerHTML='<h3>Names</h3><p class="muted">Pick a face in the view or in the faces list.</p>';return;}
  const raw=faceLines(lastGood,f),lines={...raw,title:shownText(raw.title),detail:shownText(raw.detail)},can=f.alone.length>0&&!refused;
  box.innerHTML=`<h3>Names</h3><p>${esc(lines.title)}</p>`+
   `<div class="m3-use"><label>Use for <select id="m3-use"><option value="new">New selection</option><option value="fixed">Fixed temperature</option></select></label><label for="m3-use-name" id="m3-use-name-label">Selection name</label><input id="m3-use-name" value="${esc(suggestName(f))}" spellcheck="false"><span id="m3-use-temp-box" hidden><label for="m3-use-temp">Temperature (K)</label><input id="m3-use-temp" placeholder="e.g. 330" inputmode="decimal" spellcheck="false" aria-describedby="m3-use-temp-why"></span><button type="button" id="m3-use-go"${can?'':' disabled aria-describedby="m3-use-why"'}>Apply</button>`+
   (can?'':`<small id="m3-use-why">${esc(refused?'The geometry cannot be formed; fix the problem in Messages first.':'No single name selects this face alone.')}</small>`)+`<small id="m3-use-temp-why" hidden></small><p id="m3-use-route" role="note" hidden></p></div>`+
   `<p class="muted">${esc(lines.detail)} · sides ${esc(lines.sides)}</p>${namesLists(lastGood,f)}`+
   (interiorHint(f)?`<p class="muted" id="m3-names-interior">${esc(interiorHint(f))}</p>`:'');
  const go=box.querySelector('#m3-use-go'),use=box.querySelector('#m3-use'),nameInput=box.querySelector('#m3-use-name');
  // V1: Fixed temperature takes its value here; Apply waits for a valid one and says why
  const tempBox=box.querySelector('#m3-use-temp-box'),temp=box.querySelector('#m3-use-temp'),tempWhy=box.querySelector('#m3-use-temp-why');
  const routeWhy=box.querySelector('#m3-use-route');
  // a component that takes no selections: New selection says so in place of the name, as a route problem does
  const gate=()=>{const fixed=use.value==='fixed',route=fixed?faceRouteProblem(routeNow(),{checking,refused}):takesSelections(check)?null:NO_SELECTIONS,why=route||(fixed?useTemperatureProblem(temp.value):null);
   routeWhy.hidden=!route;routeWhy.textContent=route||'';nameInput.hidden=!!route;box.querySelector('#m3-use-name-label').hidden=!!route;
   tempBox.hidden=!fixed||!!route;tempWhy.hidden=!why||!!route;tempWhy.textContent=route?'':why||'';
   go.disabled=!can||!!why;if(why)go.setAttribute('aria-describedby',route?'m3-use-route':'m3-use-temp-why');else go.removeAttribute('aria-describedby');};
  use.onchange=()=>{const fixed=use.value==='fixed';
   const route=routeNow();      // the current document's route; none known, no name
   nameInput.value=fixed?(route?styledBoundaryName(f,doc,lastGood,doc.geometry.components[componentName(doc)].features.map(x=>x.name),route)||'':''):suggestName(f);      // Y6b-2
   box.querySelector('#m3-use-name-label').textContent=fixed?'Boundary name':'Selection name';gate();};
  temp.oninput=gate;
  temp.onkeydown=e=>{if(e.key==='Enter'&&!go.disabled)go.click();};
  go.onclick=()=>{
   if(use.value==='fixed'){if(!faceRouteProblem(routeNow(),{checking,refused})&&!useTemperatureProblem(temp.value))fixedOn(nameInput.value.trim(),temp.value,f);return;}
   newSelection(f.id,nameInput.value.trim());
  };
  gate();      // the first state: New selection where the component takes none says so
 }
 // Y6b-1: the faces the open node names; for a fixed temperature, every face of its feature
 function litFaces(){
  const name=lastGood&&!checking?nodeBoundary(selection):null;if(!name)return [];      // Y6b-4: none until the check answers
  if(/^heat:fixed:/.test(selection)){const f=fixedFeatures(doc,routeNow(),lastGood,check).find(x=>x.key===name);if(f)return f.faces;}
  return resolvedFaces(lastGood,doc,check,name);
 }
 // Y6b: Add picked face on the open Fixed temperature N or selection page; a fixed temperature goes to the
 // server's check first, so a face the heat kind refuses (an inner face) is not written
 async function addPicked(){
  const f=pickedFace();if(!f)return;
  if(checking){lastNotice={text:'Wait for the check to answer, then add the face.',undo:false};renderDock();return;}      // Y6b-4
  const fixed=/^heat:fixed:(.+)$/.exec(selection),sel=/^selection:(.+)$/.exec(selection),ids=doc.geometry.components[componentName(doc)].features.map(x=>x.name);
  let next,key=null,owner;
  if(fixed&&faceRouteProblem(routeNow(),{checking,refused})){lastNotice={text:faceRouteProblem(routeNow(),{checking,refused}),undo:false};renderDock();return;}      // no route yet: say so, write nothing
  try{
   if(fixed){const route=routeNow(),feat=fixedFeatures(doc,route,lastGood,check).find(x=>x.key===fixed[1]);
    const r=addFaceToFixed(doc,route,fixed[1],f.id,lastGood,ids,check);next=r.doc;key=r.key;owner=`Fixed temperature ${feat.n}`;}
   else if(sel){next=addFaceToSelection(doc,sel[1],f.id,lastGood,ids,check);owner=sel[1];}
   else return;
  }catch(e){lastNotice={text:e.message,undo:false,error:true,refusal:true};renderDock();return;}
  const built=doc;      // committed only if the model is still the one the edit was built from (staleEdit)
  if(fixed){
   const a=await heatAccepted(next);if(!a)return;
   const stale=staleEdit(built,doc,'nothing was added. Add the face again.');
   if(stale){lastNotice={text:stale,undo:false,error:true};renderDock();return;}
   // the server's faces for the feature after the edit must be its faces before with this face (or its side)
   const route=routeNow(),before=fixedFeatures(doc,route,lastGood,check).find(x=>x.key===fixed[1]);
   const after=fixedFeatures(next,route,a.display||lastGood,a).find(x=>x.key===key);
   const problem=writtenFacesProblem({name:key,faceId:f.id,expected:[...(before?.faces||[]),...pickedFaces(f,route)],server:after?.faces||[],feature:before?.n??null});
   if(problem){lastNotice={text:problem,undo:false,error:true};renderDock();return;}
  }
  commit(next);if(key)selection=`heat:fixed:${key}`;
  lastNotice={text:`Face ${f.id} added to ${owner}.`,undo:true};ctx.render();
 }
 /** The server's check of a heat edit: false (with the kind's words in Messages) when Run would refuse it anew. */
 async function heatAccepted(next){
  let a;
  try{a=await ctx.request('/api/model3d/check',{doc:written(next),component:componentName(next)});}catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();return false;}
  if(a.ok&&a.run?.ok===false&&a.run.refused!==check?.run?.refused){
   lastNotice={text:a.run.refused,undo:false,error:true,details:a.run.code||null};renderDock();
   globalThis.document.querySelector('[data-m3-use-refusal] > p')?.focus();return null;}
  return a;
 }
 // the faces a picked face stands for in a fixed temperature: itself, or on the extrude route its side
 function pickedFaces(f,route){return route==='extrude'&&f.tag?(lastGood?.faces||[]).filter(x=>x.tag===f.tag).map(x=>x.id):[f.id];}
 // Use for → Fixed temperature: the edit goes to the server's check first, and a face the heat kind
 // refuses (an inner face) is not written; Messages shows the kind's words, the document is unchanged
 async function fixedOn(name,raw,face=null){
  const built=doc;      // committed only if the model is still the one the edit was built from (staleEdit)
  let next;
  try{next=setFixedTemperature(doc,name,raw);}catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();return;}
  let a;
  try{a=await ctx.request('/api/model3d/check',{doc:written(next),component:componentName(next)});}catch(e){lastNotice={text:e.message,undo:false,refusal:true};renderDock();return;}
  if(a.ok&&a.run?.ok===false&&a.run.refused!==check?.run?.refused){
   lastNotice={text:a.run.refused,undo:false,error:true,details:a.run.code||null};renderDock();
   globalThis.document.querySelector('[data-m3-use-refusal] > p')?.focus();return;}
  const stale=staleEdit(built,doc,'nothing was written.');
  if(stale){lastNotice={text:stale,undo:false,error:true};renderDock();return;}
  // one fixed temperature per face: a face the key covers that a fixed temperature already holds is refused
  const owned=a.ok?fixedOwnerProblem(built,name,a):null;
  if(owned){lastNotice={text:owned,undo:false,error:true};renderDock();return;}
  // the server's faces for the written name must be the picked face (on the extrude route, its side)
  let side='';
  if(face&&a.ok){const route=a.route,k=(a.boundary_keys||[]).find(x=>x.key===name);
   const want=pickedFaces(face,route),problem=writtenFacesProblem({name,faceId:face.id,expected:want,server:k?.faces||[]});
   if(problem){lastNotice={text:problem,undo:false,error:true};renderDock();return;}
   if(route==='extrude'&&extrudeTagOf(name)&&want.length>1)side=' '+sideText(name,k.faces,extrudeTagOf(name));}
  // the new node opens in Settings with its Temperature focused
  pendingFocus=`[data-m3-heat="fixed"][data-m3-key="${CSS.escape(name)}"]`;
  commit(next);selection=`heat:fixed:${name}`;lastNotice={text:fixedNoticeText(name,next)+side,undo:true};ctx.render();
 }
 function suggestName(f){
  const taken=new Set(Object.keys(doc.geometry.components[componentName(doc)].selections||{}));
  const base=(f.alone[0]||'face').replace(/[^A-Za-z0-9_]/g,'_');let name=base,k=2;while(taken.has(name))name=`${base}_${k++}`;return name;
 }
 async function newSelection(id,name){
  const built=doc;      // committed only if the model is still the one the request was built from (staleEdit)
  let reply;
  try{reply=await ctx.request('/api/model3d/selection',{doc:written(),component:componentName(doc),face:id,name});}
  catch(e){ctx.notice('Selection not made: '+e.message);return;}
  if(!reply.ok){lastNotice={text:reply.refused,undo:false,details:refusalMessage(reply).details};renderDock();ctx.notice(reply.refused);return;}
  const stale=staleEdit(built,doc,SELECTION_NOT_MADE);
  if(stale){lastNotice={text:stale,undo:false,error:true};renderDock();return;}
  commit(reply.doc);selection='form';lastNotice={text:`Selection ${name} made from face ${id}.`,undo:true};ctx.render();
 }

 // One Undo step of the model's history: Edit › Undo and the Undo button of a Messages notice
 // the notice of the undone edit goes with it; Redo shows it again (one step)
 let undoneNotice=null;
 // the walk of batch 13: Messages says what Undo and Redo did, not the edit's own "done" any longer
 function historyNotice(said,[en,ko]){if(typeof said?.en==='string'&&typeof ctx.notice==='function')ctx.notice(document.documentElement.lang==='ko'?`${said.ko??said.en}: ${ko}`:`${en}: ${said.en}.`);}
 function undoEdit(){if(!history?.canUndo)return;const said=history.undoLabel;sketch=null;cancelPull?.();doc=history.undo();drafts.clear();if(lastNotice?.undo){undoneNotice=lastNotice;lastNotice=null;}historyNotice(said,['Undone','취소했습니다.']);runCheck();ctx.render();ctx.onHistory();}
 function redoEdit(){if(!history?.canRedo)return;const said=history.redoLabel;sketch=null;cancelPull?.();doc=history.redo();drafts.clear();if(undoneNotice){lastNotice=undoneNotice;undoneNotice=null;}historyNotice(said,['Redone','다시 적용했습니다.']);runCheck();ctx.render();ctx.onHistory();}
 // an open Fixed temperature, or a generated selection's page, follows its feature after an edit, Undo or Redo
 let openFeatureNames=[];
 function followNode(){const r=followedNode(selection,doc,routeNow(),lastGood,check,openFeatureNames);selection=r.selection;openFeatureNames=r.names;}

 // ---- Messages ----
 // Q10: a refusal's Details: first its lead in the page's words, then under "For support" the engine's code, path
 // and (when the message above is Studio's own words) its sentence
 function details(lead,r,engine){
  return `<details><summary>Details</summary><p class="m3-detail-lead">${esc(lead)}</p><details class="m3-support"><summary>${esc(FOR_SUPPORT)}</summary>`+
   `<code>${esc(r.code||'')}</code>${r.path?` at <code>${esc(r.path)}</code>`:''}${engine?`<p>${esc(r.refused)}</p>`:''}</details></details>`;
 }
 function renderDock(){
  const box=$('mp-messages');if(!box)return;box.hidden=!shown;if(!shown)return;
  box.dataset.m3State=checking?'checking':'checked';box.dataset.m3Checks=String(answers);      // the browser checks wait on these
  const parts=[];
  if(refused){const m=refusalMessage(refused);
   // V10: a cylinder across a domain side: the plain suggestion first, the engine's sentence and key under Details
   const a=crossingAdvice(refused,doc,lastDomain);if(a)confirmAdvice(a,refused);
   const mine=advised.key===refused.refused,advice=a?adviceText(a,mine?advised.confirmed:{},mine?advised.gap:{}):null;
   // Y3: a Use button per value the server confirmed
   const uses=a?adviceOffers(a,mine?advised.confirmed:{},mine?advised.gap:{}).map(o=>`<button type="button" data-m3-advice-use="${esc(o.field)}:${o.value}">${esc(o.label)}</button>`).join(''):'';
   parts.push(`<div class="mp-message error" data-m3-refusal><p>${esc(advice||m.text)}</p><div class="mp-message-actions">${uses}${m.feature!==null?`<button type="button" data-m3-show="feature:${m.feature}">Show</button>`:''}</div>`+
    (m.details||advice?details(refusalLead(refused,doc,lastDomain),refused,!!advice):'')+`</div>`);}
  const off=refused?null:meshRefusal(check);
  if(off&&emptyWorkspace())parts.push('<p class="muted">Extrude a solid to enable meshing.</p>');
  else if(off){const m=refusalMessage(off),at=m.feature!==null?`feature:${m.feature}`:'mesh';
   // an estimate refusal in plain words; the engine's sentence (with its formula) and key under Details
   const unit=doc.geometry.components[componentName(doc)].length_unit,plain=meshRefusalText(off,unit),own=plain!==off.refused;
   // X4: one button per size the refusal names; it sets Mesh 1's element size (one Undo step)
   const uses=meshSizeOffers(off,unit).map(o=>`<button type="button" data-m3-use-size="${o.size}">${esc(o.label)}</button>`).join('');
   parts.push(`<div class="mp-message error" data-m3-refusal data-m3-mesh-refusal><p>${esc(own?plain:m.text)}</p><div class="mp-message-actions">${uses}<button type="button" data-m3-show="${at}">Show</button></div>`+
    (m.details||own?details(refusalLead(off,doc,lastDomain),off,own):'')+`</div>`);}
  const showNode=prestressedOf(doc)?prestressedRowOf(check?.run?.ok===false?check.run.path:heat.failure?.path)??(/^mesh\./.test(heat.failure?.path??check?.run?.path??'')?'mesh':'pre'):thermoOf(doc)?rows().find(r=>/^te/.test(r.key)&&r.problem)?.key??'te':'heat';
  if(!refused&&!off&&check?.run?.ok===false&&(heatOf(doc)||solidOf(doc)||nonlinearOf(doc)||thermoOf(doc)||prestressedOf(doc)))
   parts.push(`<div class="mp-message error" data-m3-refusal data-m3-run-refusal><p>${esc(check.run.refused)}</p><div class="mp-message-actions"><button type="button" data-m3-show="${esc(showNode)}">Show</button></div>`+
    (check.run.code?`<details><summary>Details</summary><code>${esc(check.run.code)}</code></details>`:'')+`</div>`);
  if(refusesHexahedra(doc,refused?.refused,off?.refused,check?.run?.ok===false?check.run.refused:null,failureHere()?.message))
   parts.push(`<div class="mp-message info" data-m3-use-tetrahedra><p data-cad-ko="${esc(ELEMENT_WORDS.ko.use_tetrahedra)}">${esc(ELEMENT_WORDS.en.use_tetrahedra)}</p><div class="mp-message-actions"><button type="button" data-m3-show="mesh">Show</button></div></div>`);
  if(heat.failure&&runReason({check,doc,failure:heat.failure},WORDS)===heat.failure.message)
   parts.push(`<div class="mp-message error" data-m3-run-failure><p>${esc(heat.failure.message)}</p><div class="mp-message-actions"><button type="button" data-m3-show="${esc(showNode)}">Show</button></div></div>`);
  if(lastNotice)parts.push(`<div class="mp-message ${lastNotice.error?'error" data-m3-use-refusal':'info"'}><p${lastNotice.ko?` data-cad-ko="${esc(lastNotice.ko)}"`:''}>${esc(noticeText(lastNotice))}</p><div class="mp-message-actions">${lastNotice.undo?'<button type="button" data-m3-undo>Undo</button>':''}</div>${lastNotice.details?`<details><summary>Details</summary><code>${esc(lastNotice.details)}</code></details>`:''}</div>`);
  for(const t of facesInTwo(doc,routeNow(),lastGood,check))parts.push(`<div class="mp-message warning" data-m3-face-twice><p>${esc(t)}</p></div>`);      // a face held twice, said as the model opens
  if(reasonDropped)parts.push(`<div class="mp-message warning" data-m3-reason-dropped><p data-cad-ko="${esc(REASON_DROPPED.ko)}">${esc(REASON_DROPPED.en)}</p></div>`);
  // what the reader warns of, unless the document accepts it
  const warned=(check?.run?.warnings??[]).filter(w=>w.acknowledged===null);
  if(!refused&&!checking&&warned.length)parts.push(`<div class="mp-message warning" data-m3-check-warnings>${warningLines(warned).map(t=>`<p>${esc(t)}</p>`).join('')}</div>`);
  if(drafts.size)parts.push(`<div class="mp-message warning"><p>${esc(blockReason({drafts:drafts.size}))}</p></div>`);
  box.innerHTML=parts.join('')||(checking?'<p class="muted">Checking the geometry…</p>':'<p class="muted">No problems: the geometry passes the check.</p>');
  box.querySelectorAll('.mp-message > p').forEach(p=>p.tabIndex=0);     // each message is reached by Tab
  box.querySelectorAll('[data-m3-show]').forEach(b=>b.onclick=()=>choose(b.dataset.m3Show));
  box.querySelectorAll('[data-m3-advice-use]').forEach(b=>b.onclick=()=>{
   const [field,v]=b.dataset.m3AdviceUse.split(':'),i=refused?.feature_index;
   const next=JSON.parse(JSON.stringify(doc)),f=next.geometry.components[componentName(next)].features[i];
   if(!f)return;f[field]=Number(v);commit(next);});
  box.querySelectorAll('[data-m3-use-size]').forEach(b=>b.onclick=()=>{
   const field=fieldsOf(doc,'mesh').find(f=>f.key==='mesh.element_size'),out=editField(doc,field,b.dataset.m3UseSize,{domain:check?.domain??null});
   if(out.problem){ctx.notice(out.problem);return;}
   drafts.delete(field.key);commit(out.doc);});
  box.querySelector('[data-m3-undo]')?.addEventListener('click',()=>{undoEdit();lastNotice=null;renderDock();});      // the same step as Edit › Undo
 }

 // ---- C3: Compare, two runs of this 3D model ----
 function comparePair(){
  const idx=heat.records.map((_,i)=>i),ids=idx.map(i=>heat.records[i].run),pair=defaultPair(ids.length);if(!pair)return null;    // J1: every run; pairProblem says why a pair is not taken
  let a=ids.indexOf(compare.a),b=ids.indexOf(compare.b);
  if(a<0||b<0){[a,b]=pair;compare.a=ids[a];compare.b=ids[b];}
  return [idx[a],idx[b]];
 }
 function comparePage(host){
  const pair=comparePair();
  if(!pair){host.innerHTML=`<h2>Compare</h2><p id="m3-compare-none">${esc(NEEDS_TWO)}</p>`;return;}
  // X5: a run this server holds reads its Tmax and Tmin in the run table's /extremes words; a kept record keeps "in <region>"
  const shownRecord=i=>{const r={...heat.records[i],document:plainly(heat.records[i].document)},live=heat.live[i];return live&&heat.liveValues?.get(live)?{...r,values:withExtremes(r.values,heat.liveValues.get(live))}:r;};
  const [ia,ib]=pair,A=shownRecord(ia),B=shownRecord(ib),unit=B.surface?.unit||A.surface?.unit||doc.geometry.components[componentName(doc)].length_unit;
  const pick=(id,label,at)=>`<label>${label} <select id="${id}">${heat.records.map((_,i)=>i).map(i=>`<option value="${i}"${i===at?' selected':''}>Run ${i+1}</option>`).join('')}</select></label>`;
  const problem=pairProblem(heat.records,ia,ib);
  if(problem){host.innerHTML=`<h2>Compare</h2><div class="m3-compare-pick" role="group" aria-label="Runs compared">${pick('m3-compare-a','Run A',ia)}${pick('m3-compare-b','Run B',ib)}</div><p class="m3-notice" id="m3-compare-kind" role="note">${esc(problem)}</p>`;
   const choose3=(which,i)=>{compare[which]=heat.records[i]?.run??null;ctx.render();document.getElementById(`m3-compare-${which}`)?.focus();};
   host.querySelector('#m3-compare-a').onchange=e=>choose3('a',+e.target.value);host.querySelector('#m3-compare-b').onchange=e=>choose3('b',+e.target.value);return;}   // J1
  const stopped=compareStopped(A,B,ia+1,ib+1);     // a stopped path is not a finished run: Compare refuses it
  if(stopped){host.innerHTML=`<h2>Compare</h2><div class="m3-compare-pick" role="group" aria-label="Runs compared">${pick('m3-compare-a','Run A',ia)}${pick('m3-compare-b','Run B',ib)}</div><p class="m3-notice" id="m3-compare-stopped" role="note">${esc(stopped)}</p>`;
   const choose5=(which,i)=>{compare[which]=heat.records[i]?.run??null;ctx.render();document.getElementById(`m3-compare-${which}`)?.focus();};
   host.querySelector('#m3-compare-a').onchange=e=>choose5('a',+e.target.value);host.querySelector('#m3-compare-b').onchange=e=>choose5('b',+e.target.value);return;}
  if(isSolidRecord(A)){       // E1, M1: a structure or natural frequency pair: its own rows and the inputs; no temperature
   const pre=isPrestressedRecord(A),rows=isExplicitRecord(A)?explicitCompareRows(A,B):pre?prestressedCompareRows(A,B):isWaveRecord(A)?waveCompareRows(A,B):isNonlinearRecord(A)?nonlinearCompareRows(A,B):recordKind(A.result)===ELASTIC_RECORD?structureCompareRows(A,B):modesCompareRows(A,B),changes=inputChanges(plainly(A.document),plainly(B.document));
   host.innerHTML=`<h2>Compare</h2><div class="m3-compare-pick" role="group" aria-label="Runs compared">${pick('m3-compare-a','Run A',ia)}${pick('m3-compare-b','Run B',ib)}</div>`+
    (pre?[[ia,A],[ib,B]].map(([i,r])=>prestressedNotices(r).map(t=>`<p class="m3-notice" data-m3-pre-warning role="note">${esc(`${PW().run.replace('{run}',i+1)}: ${t}`)}</p>`).join('')).join(''):'')+
    `<table class="m3-values m3-compare" id="m3-compare-values"><thead><tr><th scope="col">Quantity</th><th scope="col">Run ${ia+1} (A)</th><th scope="col">Run ${ib+1} (B)</th><th scope="col">B − A</th></tr></thead>`+
    `<tbody>${rows.map(r=>`<tr><th scope="row">${esc(r[0])}</th><td>${esc(r[1])}</td><td>${esc(r[2])}</td><td>${esc(r[3])}</td></tr>`).join('')}</tbody></table>`+
    `<h3 id="m3-compare-inputs-heading">Inputs that differ</h3>`+(changes.length?`<ul id="m3-compare-inputs" aria-labelledby="m3-compare-inputs-heading">${changes.map(c=>`<li>${esc(c)}</li>`).join('')}</ul>`:`<p id="m3-compare-inputs">${esc(SAME_INPUTS)}</p>`);
   const choose4=(which,i)=>{compare[which]=heat.records[i]?.run??null;ctx.render();document.getElementById(`m3-compare-${which}`)?.focus();};
   host.querySelector('#m3-compare-a').onchange=e=>choose4('a',+e.target.value);host.querySelector('#m3-compare-b').onchange=e=>choose4('b',+e.target.value);return;
  }
  const rows=[...compareRows(A,B,unit),...(A.result===JOULE_RECORD?jouleCompareRows(A,B):[]),...(A.result===STRESS_RECORD?stressCompareRows(A,B):[])],notes=keyNotes(A,B),changes=inputChanges(A.document,B.document);
  // the surface ΔT: on a shared mesh, from both runs' surface maps (B − A per surface node)
  const {notice,d,why}=surfaceComparison(A,B,decode);
  host.innerHTML=`<h2>Compare</h2><div class="m3-compare-pick" role="group" aria-label="Runs compared">${pick('m3-compare-a','Run A',ia)}${pick('m3-compare-b','Run B',ib)}</div>`+
   (meshRelation(A.values,B.values)==='different'?`<p class="m3-notice" id="m3-compare-rate-mesh" role="note">${esc(rateMeshText(A,B))}</p>`:'')+      // Q11
   `<table class="m3-values m3-compare" id="m3-compare-values"><thead><tr><th scope="col">Quantity</th><th scope="col">Run ${ia+1} (A)</th><th scope="col">Run ${ib+1} (B)</th><th scope="col">B − A</th></tr></thead>`+
   `<tbody>${rows.map(r=>`<tr><th scope="row">${esc(r[0])}${notes[r[0]]?`<br><small class="m3-compare-note" data-m3-key-note>${esc(notes[r[0]])}</small>`:''}</th><td>${esc(r[1])}</td><td>${esc(r[2])}</td><td>${esc(r[3])}</td></tr>`).join('')}</tbody></table>`+
   (heatRateNote(A.values,B.values)?`<p class="muted" id="m3-compare-sign">${esc(heatRateNote(A.values,B.values))}</p>`:'')+
   `<h3 id="m3-compare-inputs-heading">Inputs that differ</h3>`+(changes.length?`<ul id="m3-compare-inputs" aria-labelledby="m3-compare-inputs-heading">${changes.map(c=>`<li>${esc(c)}</li>`).join('')}</ul>`:`<p id="m3-compare-inputs">${esc(SAME_INPUTS)}</p>`)+
   `<h3>Surface temperature, B − A</h3>`+
   (notice?`<p class="m3-notice" id="m3-compare-mesh" role="note">${esc(notice)}</p>`:why?`<p class="muted" id="m3-compare-recompute">${esc(why)}</p>`:
    `<div class="m3-stage"><div id="m3-compare-slot"></div></div><div class="m3-colourbar" id="m3-compare-legend" role="img" aria-label="${esc(deltaLegend(d))}, blue to red"><span class="m3-cb-title">${esc(deltaLegend(d))}</span><span class="m3-cb-end">${esc(deltaEnds(d)[0])}</span><span class="m3-ramp" data-ramp="linear-gradient(to right,${ramp(...deltaRange(d),deltaColor)})"></span><span class="m3-cb-end">${esc(deltaEnds(d)[1])}</span></div>`);
  host.querySelectorAll('.m3-ramp').forEach(r=>{r.style.background=r.dataset.ramp;});
  const choose2=(which,i)=>{compare[which]=heat.records[i]?.run??null;ctx.render();document.getElementById(`m3-compare-${which}`)?.focus();};
  host.querySelector('#m3-compare-a').onchange=e=>choose2('a',+e.target.value);
  host.querySelector('#m3-compare-b').onchange=e=>choose2('b',+e.target.value);
  if(d){
   if(!compare.canvas){compare.canvas=document.createElement('canvas');compare.canvas.id='m3-compare-canvas';compare.canvas.tabIndex=0;
    compare.canvas.setAttribute('aria-label','Surface temperature difference B − A, blue at its minimum and red at its maximum. Arrow keys rotate, plus and minus zoom, F fits.');
    compare.viewer=new TemperatureView3D(compare.canvas,{color:deltaColor,onPick:()=>{},onCamera:what=>{compare.canvas.dataset.camera=what;}});}
   host.querySelector('#m3-compare-slot').append(compare.canvas);
   const key=`${A.run}|${B.run}`;
   if(compare.source!==key){compare.source=key;
    compare.viewer.load({...B.surface,temperature:encodeF32(d.delta),temperature_min:{value:deltaRange(d)[0],unit:'K'},temperature_max:{value:deltaRange(d)[1],unit:'K'}});}   // symmetric ΔT
  }
 }

 // X1: the server confirms a suggested value (the shape forms and meshes) before Messages names it;
 // up to three grid values per field, each one step further inside
 let advised={key:null,confirmed:{},gap:{}};
 function confirmAdvice(a,off){
  if(advised.key===off.refused)return;
  const key=off.refused,i=off.feature_index;advised={key,confirmed:{},gap:{}};
  // Y3: each gap value is named only once the server's check forms it and estimates its mesh
  for(const g of a.gaps||[])(async()=>{
   const next=JSON.parse(JSON.stringify(doc)),comp=next.geometry.components[componentName(next)];
   if(!comp.features[i])return;comp.features[i][g.field]=g.value;
   let r;try{r=await ctx.request('/api/model3d/check',{doc:written(next),component:componentName(next)});}catch{return;}
   if(advised.key!==key)return;
   if(r.ok&&r.mesh?.ok===true){advised.gap[g.field]=g.value;renderDock();}
  })();
  for(const tr of a.tries)(async()=>{
   for(const v of tr.values){
    const next=JSON.parse(JSON.stringify(doc)),comp=next.geometry.components[componentName(next)];
    if(!comp.features[i])return;comp.features[i][tr.field]=v;
    let r;try{r=await ctx.request('/api/model3d/check',{doc:written(next),component:componentName(next)});}catch{return;}
    if(advised.key!==key)return;
    if(r.ok&&r.mesh?.ok===true){advised.confirmed[tr.field]=v;renderDock();return;}
   }
  })();
 }

 // ---- text typed and not applied ----
 /** [{row, names}] of the value forms that hold text not applied: those shown, then those of the rows that were left. A
  * row that is gone, or that has no such form any more (another study), holds nothing. */
 function typedForms(){
  if(!doc||isCadDocument(doc))return [];
  const out=[],names=shown?typedNames($('inspector')):[],now=selection;if(names.length)out.push({row:now,names});
  const there=new Set(rows().map(r=>r.key));
  try{for(const [row,typed] of [...typedRows.typed]){
   selection=row;const page=globalThis.document.createElement('div');page.innerHTML=there.has(row)?settings():'';
   restoreTyped(page,typed,{always:true});const held=typedNames(page);
   if(held.length)out.push({row,names:held});else typedRows.typed.delete(row);
  }}finally{selection=now;}
  return out;
 }
 /** The words that stop Run and Save, or null; the first such form is shown with its text and takes the focus. */
 function typedStop(){
  const held=typedForms();if(!held.length)return null;
  if(shown){if(held[0].row!==selection||ctx.ui.page!=='Model')choose(held[0].row);focusTyped($('inspector'));}
  return typedWords([...new Set(held.flatMap(h=>h.names))]);
 }
 // ---- the page ----
 function renderPage(){
  const page=ctx.ui.page,main=document.querySelector('main');
  main.dataset.page=page;main.classList.toggle('connecting',false);main.classList.toggle('choosing',page==='Applications');main.classList.remove('comparing');
  $('view-title').textContent=page==='Applications'?'Model library':'Graphics';
  $('view-detail').textContent=page==='Applications'?(ctx.projectLine?.()||'Choose a model'):'Interactive 3D view';
  markPageTabs(document.querySelector('.page-tabs'),page==='Applications'?'Applications':page==='Compare'?'Compare':'Model');
  if(page==='Compare'){$('view-title').textContent='Compare';$('view-detail').textContent='Two runs of this 3D model';}
  if(isCadDocument(doc)){
   document.querySelectorAll('[data-command-node]').forEach(b=>{b.disabled=true;b.onclick=null;});
   document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
   const toolbar=document.querySelector('.workspace > .toolbar');if(toolbar)toolbar.style.display='none';
   document.querySelector('.workspace > .note').textContent='';
   for(const id of ['run-model3d','run-optical','run-heat','run-joule','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
   cadPanel.render(ctx,doc,cadResult,cadMessage,(next,label=null,options={})=>checkCad(next,true,label,options),cadDrafts,(key,raw,previous)=>{
    ++request;checking=false;
    if(raw===previous||(raw!==''&&typeof previous==='number'&&Number(raw)===previous))cadDrafts.delete(key);else cadDrafts.set(key,raw);
    ctx.onDraft?.();
   },()=>{++request;checking=false;cadDrafts.clear();cadMessage='';cadCode=null;cadRefused=null;ctx.render();},heat.records,()=>checking,cadRefused);
   const box=$('mp-messages');if(box){if(cadCode)box.dataset.code=cadCode;else delete box.dataset.code;}      // the refusal's stable code
   return;
  }
  document.querySelectorAll('[data-command-node]').forEach(b=>{b.disabled=page==='Applications';b.onclick=()=>{const key=({Geometry:'geometry',Materials:'materials',Mesh:'mesh',Study:'study'})[b.dataset.commandNode];choose(key);if(key==='mesh')meshFromRibbon();};});
  document.querySelectorAll('[data-view]').forEach(b=>b.hidden=true);
  const toolbar=document.querySelector('.workspace > .toolbar');if(toolbar)toolbar.style.display=page==='Model'?'flex':'none';
  const here=rows().find(r=>r.key===selection),thermo=!!thermoOf(doc),line=thermoLine('page_note');
  put($('breadcrumb'),'Model / '+(here?.label||'Geometry 1'),here?.labelKo?`모델 / ${here.labelKo}`:null);
  document.querySelector('.workspace > .note').textContent=MODEL3D_NOTE;
  put(document.querySelector('.workspace > .note'),thermo?line.en:MODEL3D_NOTE,thermo?line.ko:null);
  $('solver-log').hidden=true;$('workflow').hidden=true;
  for(const id of ['run-optical','run-heat','run-joule','run-multiphysics','run-multiphysics-reason','add-physics','add-coupling','run-options','run-baseline-option'])if($(id))$(id).hidden=true;
  // V11: the ribbon's Compute has Run for the 3D model (it runs, or Messages gives the header's reason)
  let run3=$('run-model3d');
  if(!run3){run3=document.createElement('button');run3.type='button';run3.id='run-model3d';run3.textContent='Run';
   document.querySelector('.solve-commands .ribbon-commands')?.prepend(run3);}
  run3.hidden=page==='Applications';run3.disabled=!!heat.run;run3.onclick=()=>runFromRibbon();
  const steps=$('sequence');if(steps)steps.innerHTML=explicitOf(doc)?`<span class="sequence-empty">${esc(XW.study)}: Run meshes the component and solves ${esc(XW.kind)} over ${esc(listedTimes(doc.study?.time).length)} output times.</span>`:   // X1
   thermo?sayBoth(thermoLine('sequence'),'span','class="sequence-empty"'):`<span class="sequence-empty" translate="no">${esc(sequenceText(treeRows(doc),isTransient(doc)||!!moistureOf(doc)))}</span>`;   // T1
  followNode();
  drawTree();
  const inspector=$('inspector'),keeps=ctx.kept&&selection==='materials'&&!isCadDocument(doc);
  drawPanel(inspector,title,`${page}/${selection}`,()=>{
   keepTyped(inspector,()=>{inspector.innerHTML=settings()+(keeps?keptHtml(ctx.kept.list(),{esc,problem:keptProblem}):'');bindSettings(inspector);},typedRows,selection);
   markRows($('tree'),typedRows,'data-m3-node');
   if(!keeps)keptProblem='';
   else{const model=history;bindKept(inspector,ctx.kept,{doc:()=>history===model?doc:null,commit,notice:t=>ctx.notice(t),render:()=>{if(shown)ctx.render();},problem:t=>{keptProblem=t;},save:saveText});}
  },()=>{if(shown)ctx.render();});
  const host=$('canvas');
  if(page==='Applications')ctx.applications(host);
  else if(page==='Compare')comparePage(host);
  else graphics(host);
  renderDock();
 }

 return {
  card:()=>card,kind:'model3d',
  /** The session file name Export suggests: the card's, else the card 1 name of before. */
  sessionFile:()=>isCadDocument(doc)?cadSessionFile(doc):doc?.name===BLANK3D.title?'sketched-model-3d.json':(CARDS3D.find(c=>c.id===card)||CARD3D).sessionFile,
  active:()=>shown,inProject:()=>inProject,
  /** Q1: the dock heading: the state of the model and its last run. */
  sequenceHeading:()=>model3dSequenceHeading(written(),heat.records),
  open,
  /** A model3d session read by parseSession: its document (and the title the project gives it). */
  openSession:(session,{asTitle,card:from}={})=>open(session.document,{asTitle,runs:session.runs||[],card:from,cadReplay:session.cadReplay}),
  show(){if(!inProject)return;shown=true;ctx.onShow?.();ctx.ui.page='Model';ctx.render();},
  leave(){if(shown&&!isCadDocument(doc))setAside($('inspector'),typedRows);cancelPull?.();stopJob();stopRun();shown=false;if($('run-model3d'))$('run-model3d').hidden=true;const box=$('mp-messages');if(box){box.hidden=true;box.replaceChildren();delete box.dataset.m3State;}},
  /** The words that ask to wait while leaving the page would end its run or mesh, or null. */
  holds:()=>!shown||patience.unanswered>=SILENT?null:heat.run||heat.starting?'Wait for the 3D run to finish, or cancel it.':mesh.job||mesh.starting?'Wait for the 3D mesh to finish, or cancel it.':null,
  close(){++request;cadPanel.reset();cadDrafts.clear();cadResult=null;cadMessage='';cadCode=null;cadRefused=null;checking=false;cancelPull?.();sketch=null;pullMode=false;stopJob();stopRun();card=null;heat.records=[];heat.live=[];heat.liveValues=new Map();mesh.view=null;mesh.status=null;shown=false;inProject=false;doc=null;history=null;check=null;refused=null;lastGood=null;typedRows.forget();},
  renderPage,
  canUndo:()=>!!history?.canUndo,canRedo:()=>!!history?.canRedo,
  /** The {en, ko} label of the entry Undo or Redo would apply, or null (unlabelled or none). */
  undoLabel:()=>history?.undoLabel??null,redoLabel:()=>history?.redoLabel??null,
  /** The current document revision (changes with every recorded edit, Undo and Redo). */
  revision:()=>history?.revision??null,
  undo:()=>undoEdit(),
  redo:()=>redoEdit(),
  drafts:()=>isCadDocument(doc)?cadDrafts.size+Number(checking):drafts.size,
  blockText:()=>isCadDocument(doc)?(cadDrafts.size||checking?'Finish or cancel the current CAD edit.':'CAD sketch and extrusion'):drafts.size?blockReason({drafts:drafts.size}):null,
  /** Whether text is typed in a form with a button of its own and not applied: it is in no document. */
  typed:()=>typedForms().length>0,
  /** Why Save writes nothing while it is so, with that form shown; or null. */
  typedStop:()=>typedStop(),
  projectTitle:()=>title,
  /** What "changed" counts for the project: the document and the kept runs (no view state). */
  contentStamp:()=>doc?documentDigest(written())+'|'+heat.records.map(r=>r.run).join(','):null,
  sessionText:()=>writeModel3dSession(written(),null,heat.records),
  document:()=>doc&&written(),
  /** One CAD edit from outside the panel (File › Import CAD file…): replayed, then one history entry. */
  cadEdit:(next,label)=>isCadDocument(doc)&&!checking?checkCad(next,true,label):Promise.resolve({ok:false}),
  /** V2: the kept run records (for Replace's Undo). */
  records:()=>heat.records.slice(),
  /** S16: the index of the run shown in Results (Save keeps its map first), or null. */
  shownRun:()=>heat.shown,
  state:()=>({check,refused,selection,face,mesh:{job:mesh.job,status:mesh.status?.status||null,view:!!mesh.view,pane:mesh.pane},
   heat:{runs:heat.records.length,live:heat.live.slice(),running:heat.run?.id||null,status:heat.status?.status||null,shown:heat.shown,failure:heat.failure?.message||null}}),
 };
}
