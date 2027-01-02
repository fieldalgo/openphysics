// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// The 3D model's electromagnetic and acoustic kinds (W1): Driven guide (em.driven3d), Induction heating
// (em.induction_heating3d), Acoustic pressure (acoustics.pressure3d) and Acoustic modes (acoustics.modes3d), solved
// by the run route (simcase.studio.driven3d_runs, induction3d_runs, acoustics3d_runs, acoustic_modes3d_runs).
// Pure functions of the document (each edit a new document, one Undo step):
//   - Adding a kind replaces the model's physics entry (its settings dropped with a note; Undo restores them);
//     removing it deletes the entry, so add then remove gives the document back.
//   - Driven guide: the frequency, the ports (an ordered list of boundary names), the absorbing faces, the element
//     order and each material's relative permittivity (real, or re + im i with Im ≥ 0).
//   - Induction heating: the frequency, the solenoid coils (centre, inner and outer radius, z range, turns,
//     current), the flux walls, the fixed temperatures, inward heat fluxes and convection, and each material's
//     electrical conductivity, relative permeability and thermal conductivity.
//   - Acoustic pressure: the frequencies, the prescribed pressure, the outward normal velocity and the specific
//     acoustic impedance per boundary, each material's speed of sound and mass density. Acoustic modes: the mode
//     count, a zero pressure (a pressure-release face) and the materials.
//   A setter refuses a value outside its form in named words before the document changes; the engine's own
//   refusals come back from Run's check in its words.
// The results: the record keeps every menu entry's fields at the surface (a driven port's |E| and phases per
// surface triangle; a frequency's |p|, arg p and SPL per surface node; a mode's shape per surface node; the
// induction temperature per node and |B|, the loss density and the heat flux magnitude per triangle), so a run
// opened from a file draws every entry. The words of this module are in STRINGS (English and Korean, equal keys).
// M2: Magnetostatics (em.magnetostatics3d), Eddy currents (em.eddy_current3d), Piezoelectric modes
// (piezoelectric.modes3d) and Piezoelectric response (piezoelectric.harmonic3d), solved by magnetostatics3d_runs,
// eddy_current3d_runs, piezo_modes3d_runs and piezo_harmonic3d_runs:
//   - Magnetostatics: the solenoid coils, the solid conductors (region, two terminals, current), the flux walls and
//     each material's relative permeability, remanent flux density (x, y, z) or Fröhlich B-H curve (a table curve is
//     shown and kept as written). Eddy currents: the frequency, coils, conductors, flux walls, σ and μr.
//   - Piezoelectric modes: the supports (fixed or roller), the ground, terminal and floating electrodes, the mode
//     count, the element order and each material's mass density (the tensors are kept as written). Piezoelectric
//     response: the frequencies, supports, the electrodes' voltages, the floating electrodes, the element order and
//     the mass density.
//   The magnetic records keep each field per surface triangle (the tetrahedron's value); a piezoelectric mode's
//   shape per surface node is drawn deformed (as a natural frequency is); a frequency's |u|, |φ| and arg φ per
//   surface node.
// R12: Acoustic pressure takes narrow ducts (a region's circle radius or slit gap and the gas's ambient
// temperature; the region's material gives η, κ and c_p): the engine's viscous and thermal losses; the record's
// values list each narrow region's effective density and bulk modulus. Topology optimization
// (mechanics.topology3d, topology3d_runs): fixed supports, tractions, a body force, the volume fraction, the
// filter radius and the optimizer's limits; the record keeps the filtered and design densities per surface
// triangle and |u| of the final design per surface node.
// C1: Conjugate heat (thermal.conjugate3d, conjugate3d_runs) is shown, run and compared here; its document is
// written as a file (the flow block, the fluid and solid materials and the heat conditions), so this page adds no
// entry for it and edits none of its keys. The record keeps the temperature and the flow speed per surface node.
// Moving conductors (em.moving_conductor3d, moving_conductor3d_runs) are shown, run and compared here; the document is
// written as a file (the motion entries, the coils or the applied field, the flux walls), so this page adds no entry
// for it and edits none of its keys. The record keeps |B|, |J|, the Joule power density, the speed |v| and the
// magnetic Péclet number per surface triangle; the values list each moving body's Lorentz force, torque and loss.
// 3D flow (flow.stokes3d and flow.navier_stokes3d, flow3d_runs): the type (switching keeps the conditions), a
// prescribed velocity (x, y, z) or a traction (x, y, z) per boundary, in the document's order (at an edge two
// velocity boundaries share, the one written first holds), a body force, each material's dynamic viscosity and,
// for Navier–Stokes, its mass density. The record keeps |u|, u_x, u_y, u_z and p per surface node; the values list
// each boundary's flow rate and force, the mass balance and, for Stokes, the force balance.
// The moisture kinds (moisture.transient3d, mechanics.hygrothermal3d) go to workspace-model3d-moisture.mjs, a spinning component
// (mechanics.rotating_modes3d) to workspace-model3d-rotating.mjs.
import {writtenNumber,componentsOf} from './workspace-number.mjs';
import {perTriangle} from './workspace-model3d-fields.mjs';
import {modesSurface} from './workspace-model3d-modes.mjs';
import {MOISTURE,HYGROTHERMAL,MOISTURE_RECORD,HYGROTHERMAL_RECORD,MOISTURE_QUANTITIES,PACKED,TIME_WORD,isMoistureKind,isMoistureRecord,moistureName,
 moistureRunWords,moistureRows,markedMoistureRows,moistureMenu,moistureValues,moistureValueRows,moistureProbeText,moistureCompareRows} from './workspace-model3d-moisture.mjs';
import {CELL_STIFFNESS,CELL_CONDUCTIVITY,CELL_STIFFNESS_RECORD,CELL_CONDUCTIVITY_RECORD,CELL_QUANTITIES,CELL_PACKED,CASE_WORD,isCellKind,isCellRecord,cellName,cellRunWords,
 cellRows,markedCellRows,cellMenu,cellValues,cellValueRows,cellProbeText,cellCompareRows} from './workspace-model3d-cell.mjs';
import {ROTATING,ROTATING_RECORD,ROTATING_QUANTITIES,isRotating,isRotatingRecord,rotatingName,rotatingRunWords,rotatingRows,markedRotatingRows,rotatingMenu,MODE_WORD,
 rotatingSurface,rotatingValueRows,rotatingProbeText,rotatingCompareRows,PACKED_ROTATING} from './workspace-model3d-rotating.mjs';
import {unitsOf,inSi} from './workspace-units.mjs';
import {refuseSwitch} from './workspace-model3d-switches.mjs';

export const DRIVEN='em.driven3d';
export const INDUCTION='em.induction_heating3d';
export const PRESSURE='acoustics.pressure3d';
export const AMODES='acoustics.modes3d';
export const DRIVEN_RECORD='em-driven3d-run-v1';
export const INDUCTION_RECORD='em-induction-heating3d-run-v1';
export const PRESSURE_RECORD='acoustics-pressure3d-run-v1';
export const AMODES_RECORD='acoustics-modes3d-run-v1';
export const MAGNETOSTATICS='em.magnetostatics3d';
export const EDDY='em.eddy_current3d';
export const PIEZO_MODES='piezoelectric.modes3d';
export const PIEZO_HARMONIC='piezoelectric.harmonic3d';
export const MAGNETOSTATICS_RECORD='em-magnetostatics3d-run-v1';
export const EDDY_RECORD='em-eddy-current3d-run-v1';
export const PIEZO_MODES_RECORD='piezoelectric-modes3d-run-v1';
export const PIEZO_HARMONIC_RECORD='piezoelectric-harmonic3d-run-v1';
export const TOPOLOGY='mechanics.topology3d';
export const TOPOLOGY_RECORD='mechanics-topology3d-run-v1';
export const CONJUGATE='thermal.conjugate3d';
export const CONJUGATE_RECORD='thermal-conjugate3d-run-v1';
export const MOVING='em.moving_conductor3d';
export const MOVING_RECORD='em-moving-conductor3d-run-v1';
export const STOKES3D='flow.stokes3d';
export const NAVIER_STOKES3D='flow.navier_stokes3d';
export const STOKES3D_RECORD='flow-stokes3d-run-v1';
export const NAVIER_STOKES3D_RECORD='flow-navier-stokes3d-run-v1';
const FLOW=Object.freeze([STOKES3D,NAVIER_STOKES3D]);
const FLOW_RECORDS=Object.freeze([STOKES3D_RECORD,NAVIER_STOKES3D_RECORD]);
export const WAVE_KINDS=Object.freeze([DRIVEN,INDUCTION,PRESSURE,AMODES,MAGNETOSTATICS,EDDY,PIEZO_MODES,PIEZO_HARMONIC,TOPOLOGY,CONJUGATE,...FLOW,MOVING,MOISTURE,HYGROTHERMAL,CELL_STIFFNESS,CELL_CONDUCTIVITY,ROTATING]);
export const WAVE_RECORDS=Object.freeze([DRIVEN_RECORD,INDUCTION_RECORD,PRESSURE_RECORD,AMODES_RECORD,MAGNETOSTATICS_RECORD,EDDY_RECORD,
 PIEZO_MODES_RECORD,PIEZO_HARMONIC_RECORD,TOPOLOGY_RECORD,CONJUGATE_RECORD,...FLOW_RECORDS,MOVING_RECORD,MOISTURE_RECORD,HYGROTHERMAL_RECORD,CELL_STIFFNESS_RECORD,CELL_CONDUCTIVITY_RECORD,ROTATING_RECORD]);
export const isFlowKind=type=>FLOW.includes(type);
export const isFlowRecord=r=>FLOW_RECORDS.includes(r?.result);
/** The physics entry name Studio writes for each kind. */
export const ENTRY_KEY=Object.freeze({[DRIVEN]:'guide',[INDUCTION]:'heat',[PRESSURE]:'acoustics',[AMODES]:'modes',
 [MAGNETOSTATICS]:'field',[EDDY]:'field',[PIEZO_MODES]:'piezo',[PIEZO_HARMONIC]:'piezo',[TOPOLOGY]:'design',[CONJUGATE]:'cooling',
  [STOKES3D]:'flow',[NAVIER_STOKES3D]:'flow',[MOVING]:'motion',
 [MOISTURE]:'moisture',[HYGROTHERMAL]:'moisture'});
const COIL_KINDS=Object.freeze([INDUCTION,MAGNETOSTATICS,EDDY]);
const MAGNETIC=Object.freeze([MAGNETOSTATICS,EDDY]);
const PIEZO=Object.freeze([PIEZO_MODES,PIEZO_HARMONIC]);
export const MAXIMUM_FREQUENCIES=100;
export const MAXIMUM_MODES=100;
export const MAXIMUM_TURNS=1e6;
/** The words of the eight kinds, in English and Korean (equal key sets; K9). */
export const STRINGS=Object.freeze({
 en:Object.freeze({
  driven:'Driven guide (3D)',induction:'Induction heating (3D)',pressure:'Acoustic pressure (3D)',modes:'Acoustic modes (3D)',
  add_driven:'Add Driven guide',add_induction:'Add Induction heating',add_pressure:'Add Acoustic pressure',add_modes:'Add Acoustic modes',
  removed:'Settings of the earlier physics removed; Undo restores them.',
  frequency:'Frequency',frequencies:'Frequencies',ports:'Ports',absorbing:'Absorbing faces',element_order:'Element order',
  matched_layer:'Matched layer',matched_layer_hint:'side and thickness, inside the domain: z1 15 mm, x0 10 mm',layer_return:'Came back from the layer (estimate)',
  permittivity:'Relative permittivity εr',conductivity:'Electrical conductivity σ',permeability:'Relative permeability μr',
  thermal_conductivity:'Thermal conductivity k',speed_of_sound:'Speed of sound c',mass_density:'Mass density ρ',
  coil:'Coil',coils:'Coils',centre:'Centre (x, y)',inner_radius:'Inner radius',outer_radius:'Outer radius',zmin:'z from',zmax:'z to',
  turns:'Turns',current:'Current (amplitude)',flux_walls:'Flux walls',fixed_temperature:'Fixed temperature',
  inward_heat_flux:'Inward heat flux',convection:'Convection',heat_transfer_coefficient:'Heat transfer coefficient',
  ambient_temperature:'Ambient temperature',prescribed_pressure:'Prescribed pressure',normal_velocity:'Outward normal velocity',
  impedance:'Specific acoustic impedance',mode_count:'Mode count',materials:'Materials',no_port:'not set: add a port',
  no_coil:'not set: add a coil',no_drive:'not set: add a velocity or a pressure',other_faces_pec:'every other outer face is a perfect conductor',
  other_faces_rigid:'every other outer face is rigid',port:'Port',mode:'Mode',
  electric_field:'|E|',phase_x:'Phase of E_x',phase_y:'Phase of E_y',phase_z:'Phase of E_z',temperature:'Temperature',
  flux_density:'|B|',loss_density:'Loss density',heat_flux:'Heat flux |q|',pressure_magnitude:'|p|',pressure_phase:'Phase of p',
  spl:'Sound pressure level',mode_shape:'Mode shape p',lost_power:'Lost power fraction',
  lost_power_note:'Lost power is what materials, absorbing faces, a matched layer and the ports take in; what an opening radiates goes into the layer. Without loss, about 1e-4 (up to 1e-3 near a strong obstacle) comes from the mesh and from decaying modes at the ports, not from a fault. A clearly negative value is a fault.',
 reciprocity:'Reciprocity residual',
  induced_power:'Induced power',generated_heat:'Generated heat rate',outward_heat:'Heat rate out',resistance:'Resistance R',
  inductance:'Inductance L',reactance:'Reactance ωL',region_power:'Induced power in',heat_rate:'Heat rate out of',tmin:'T min',tmax:'T max',
  largest_p:'Largest |p|',largest_spl:'Largest level',natural_frequency:'Natural frequency',no_value:'grey: no value',
  no_fields:'This run saved no fields (results.save_fields is false): its S-parameters are in the table.',
  run_driven:'S-parameters · |E|',run_induction:'Temperature · loss density · |B|',run_pressure:'Acoustic pressure · SPL',
  run_modes:'Acoustic modes',phase_note:'A phase has no value (grey) where its modulus is below 1e-6 of the largest.',
  spl_note:'SPL = 20 log10(|p| / (√2 · 20 µPa)) dB: |p| is the amplitude, the level re 20 µPa rms.',
  convention:'Complex values follow exp(−iωt).',mixed:'Compare takes two runs of one kind.',
  magnetostatics:'Magnetostatics (3D)',eddy:'Eddy currents (3D)',piezo_modes:'Piezoelectric modes (3D)',piezo_harmonic:'Piezoelectric response (3D)',
  add_magnetostatics:'Add Magnetostatics',add_eddy:'Add Eddy currents',add_piezo_modes:'Add Piezoelectric modes',add_piezo_harmonic:'Add Piezoelectric response',
  conductor:'Conductor',conductors:'Conductors',region:'Region',terminals:'Terminals (in, out)',no_magnetic_port:'not set: add a coil or a conductor',
  remanence:'Remanent flux density B_r',bh_model:'B-H curve (Fröhlich)',initial_permeability:'Initial relative permeability μi',
  saturation:'Saturation flux density B_s',bh_table:'B-H table (kept as written)',other_faces_natural:'every other outer face is natural (n × H = 0)',
  supports:'Supports',support:'Support',fixed:'fixed',roller:'roller',ground_electrodes:'Ground electrodes',terminal_electrode:'Terminal electrode',
  floating_electrodes:'Floating electrodes',electric_potential:'Electrode voltage',no_electrode:'not set: add the electrodes',
  no_potential:'not set: add an electrode voltage',other_faces_free:'every other outer face is free and uncharged',tensors:'tensors kept as written',
  flux_density_x:'B_x',flux_density_y:'B_y',flux_density_z:'B_z',magnetic_field:'|H|',current_density:'|J|',
  joule_density:'Joule power density',piezo_shape:'Mode shape |u|',piezo_shape_x:'Mode shape u_x',piezo_shape_y:'Mode shape u_y',
  piezo_shape_z:'Mode shape u_z',displacement:'|u|',potential_magnitude:'|φ|',potential_phase:'Phase of φ',
  flux_linkage:'Flux linkage',magnetic_energy:'Magnetic energy',coenergy:'Magnetic coenergy',newton:'Newton iterations',
  newton_residual:'Newton relative residual',impedance_z:'Impedance Z',resistance_matrix:'R',inductance_matrix:'L',
  resonant:'Resonance f_r',antiresonant:'Antiresonance f_a',coupling:'k²',pairing:'Pairing',mac:'MAC',residual:'Relative residual',
  admittance:'Admittance Y',driven_electrode:'Driven electrode',largest_u:'Largest |u|',no_admittance:'no admittance (no single driven electrode)',
  run_magnetostatics:'Magnetostatics · |B|',run_eddy:'Eddy currents · Z · |B|',run_piezo_modes:'Piezoelectric modes · f_r, f_a',
  run_piezo_harmonic:'Piezoelectric response · Y',shape_relative:'The shape is relative (mass-normalised), drawn on the deformed surface.',
 topology:'Topology optimization (3D)',add_topology:'Add Topology optimization',narrow_duct:'Narrow duct',narrow_ducts:'Narrow ducts',
  cross_section:'Cross-section',circle:'circle',slit:'slit',duct_radius:'Radius',duct_gap:'Gap (full width)',
  dynamic_viscosity:'Dynamic viscosity η',specific_heat:'Specific heat capacity c_p',effective_density:'Effective density ρ_eff',
  effective_bulk_modulus:'Effective bulk modulus K_eff',traction:'Traction',body_force:'Body force density',
  volume_fraction:'Volume fraction',filter_radius:'Filter radius',optimizer:'Optimizer',penalization:'Penalization p',
  minimum_stiffness:'Minimum stiffness ratio',move_limit:'Move limit',relative_tolerance:'Relative tolerance',
  iteration_limit:'Iteration limit',no_support:'not set: add a fixed support',no_load:'not set: add a traction or a body force',
  filtered_density:'Density ρ',design_density:'Design variable x',displacement_final:'|u| of the final design',
  compliance:'Compliance',initial_compliance:'Compliance at the start',updates:'Updates',stopped:'Stopped',
  final_volume:'Final volume fraction',last_update:'Largest change of the last update',largest_u:'Largest |u|',
  run_topology:'Topology optimization · ρ',topology_note:'ρ is the filtered density: 0 is void, 1 is solid; gray values lie between. Judge convergence on the compliance as well.',
  other_faces_traction_free:'every other outer face is traction free',solid_kept:'E and ν from the material',
  conjugate:'Conjugate heat (3D)',run_conjugate:'Conjugate heat · T',navier_stokes:'Navier–Stokes',stokes:'Stokes',
  supg:'SUPG',none:'no stabilization',other_faces_insulated:'every other outer face is a wall, insulated',
  no_inlet:'not set: the flow block needs a prescribed velocity',no_fixed_temperature:'no fixed temperature: an inlet needs one',
  conjugate_velocity:'Prescribed velocity',heat_source:'Heat source density',flow_speed:'Flow speed |u|',tmean:'Mean T',
  mixing_cup:'Mixing-cup T at',solid_to_fluid:'Heat to the fluid from',pressure_drop:'Pressure drop',
  energy_balance:'Relative energy balance',cell_peclet:'Largest cell Péclet number',warning:'Warning',
  moving:'Moving conductors (3D)',run_moving:'Moving conductors · |B|',conductor_speed:'Conductor speed |v|',
  magnetic_peclet:'Magnetic Péclet number',motion_body:'Moving body',translation:'translation',rotation:'rotation',
  lorentz_force:'Lorentz force',lorentz_torque:'Lorentz torque',body_loss:'Loss',conductor_loss:'Conductor loss',
  peclet_max:'Largest element Péclet number',skin_cells:'Skin layer (cells)',flux_wall_exits:'Flux-wall exits (faces)',
  wall_image:'Walls\' image χ(ρ/d)²',formulation:'Formulation',flux_walls:'Flux walls',other_faces_natural:'every other outer face is natural (n × H = 0)',
  applied_field:'Applied flux density',edges:'Edges',scope:'Scope',acknowledged:'acknowledged',
  moving_file:'This page shows and runs a moving-conductor document; write its keys in the file (Open, or Examples) and open it again.',
  conjugate_file:'This page shows and runs a conjugate heat document; write its keys in the file (Open, or Examples) and open it again.',
  stokes3d:'Stokes flow (3D)',navier_stokes3d:'Navier–Stokes flow (3D)',add_stokes3d:'Add Stokes flow',
  add_navier_stokes3d:'Add Navier–Stokes flow',flow_type:'Type',prescribed_velocity:'Velocity',no_velocity:'not set: add a velocity (a wall is 0, 0, 0)',
  other_faces_stress_free:'every other outer face is stress free (fluid may cross it)',first_holds:'written first, holds at shared edges',
  speed:'Speed |u|',velocity_x:'Velocity u_x',velocity_y:'Velocity u_y',velocity_z:'Velocity u_z',flow_pressure:'Pressure p',
  run_flow:'Flow · |u|',flow_rate:'Flow rate (outward)',force_on_fluid:'Force on the fluid',mass_balance:'Mass balance',
  force_balance:'Force balance (with the body force)',pressure_range:'Pressure',pressure_gauge:'Pressure gauge',
  dissipation:'Viscous dissipation',split_tetrahedra:'Corner tetrahedra split',newton_steps:'Newton steps',
  last_residual:'Last Newton residual',largest_speed:'Largest |u|',estimate:'Estimate before the solve',about_forces:'About the forces',
 }),
 ko:Object.freeze({
  driven:'구동 도파관 (3D)',induction:'유도 가열 (3D)',pressure:'음압 (3D)',modes:'음향 모드 (3D)',
  add_driven:'구동 도파관 추가',add_induction:'유도 가열 추가',add_pressure:'음압 추가',add_modes:'음향 모드 추가',
  removed:'이전 물리 설정을 지웠습니다. 실행 취소로 되돌립니다.',
  frequency:'주파수',frequencies:'주파수들',ports:'포트',absorbing:'흡수 면',element_order:'요소 차수',
  matched_layer:'정합층',matched_layer_hint:'정의역 안쪽의 면과 두께: z1 15 mm, x0 10 mm',layer_return:'층에서 되돌아온 몫 (추정)',
  permittivity:'비유전율 εr',conductivity:'전기 전도도 σ',permeability:'비투자율 μr',
  thermal_conductivity:'열전도도 k',speed_of_sound:'음속 c',mass_density:'밀도 ρ',
  coil:'코일',coils:'코일들',centre:'중심 (x, y)',inner_radius:'안쪽 반지름',outer_radius:'바깥 반지름',zmin:'z 시작',zmax:'z 끝',
  turns:'감은 수',current:'전류 (진폭)',flux_walls:'자속 벽',fixed_temperature:'고정 온도',
  inward_heat_flux:'들어오는 열유속',convection:'대류',heat_transfer_coefficient:'열전달 계수',
  ambient_temperature:'주변 온도',prescribed_pressure:'지정 음압',normal_velocity:'바깥 법선 속도',
  impedance:'비음향 임피던스',mode_count:'모드 수',materials:'재료',no_port:'미설정: 포트를 추가하세요',
  no_coil:'미설정: 코일을 추가하세요',no_drive:'미설정: 속도나 음압을 추가하세요',other_faces_pec:'나머지 바깥 면은 완전 도체입니다',
  other_faces_rigid:'나머지 바깥 면은 강체입니다',port:'포트',mode:'모드',
  electric_field:'전기장 |E|',phase_x:'E_x 위상',phase_y:'E_y 위상',phase_z:'E_z 위상',temperature:'온도',
  flux_density:'자속 밀도 |B|',loss_density:'손실 밀도',heat_flux:'열유속 |q|',pressure_magnitude:'음압 |p|',pressure_phase:'p 위상',
  spl:'음압 레벨',mode_shape:'모드 형상 p',lost_power:'손실 전력 비율',
  lost_power_note:'손실 전력은 재질, 흡수면, 정합층, 포트가 흡수한 전력입니다. 열린 끝에서 나간 전력은 정합층이 흡수합니다. 손실이 없는 모델에서도 1e-4쯤(강한 장애물 가까이에서는 1e-3까지)은 메시와 포트에 닿은 감쇠 모드에서 생기며 고장이 아닙니다. 뚜렷한 음수는 고장입니다.',
 reciprocity:'상반성 잔차',
  induced_power:'유도 전력',generated_heat:'발생 열량',outward_heat:'밖으로 나가는 열량',resistance:'저항 R',
  inductance:'인덕턴스 L',reactance:'리액턴스 ωL',region_power:'영역의 유도 전력',heat_rate:'경계 밖으로 나가는 열량',tmin:'최저 T',tmax:'최고 T',
  largest_p:'최대 |p|',largest_spl:'최대 레벨',natural_frequency:'고유 주파수',no_value:'회색: 값 없음',
  no_fields:'이 실행은 장을 저장하지 않았습니다(results.save_fields가 false). S-파라미터는 표에 있습니다.',
  run_driven:'S-파라미터 · |E|',run_induction:'온도 · 손실 밀도 · |B|',run_pressure:'음압 · 음압 레벨',
  run_modes:'음향 모드',phase_note:'크기가 최댓값의 1e-6보다 작은 곳의 위상은 값이 없습니다(회색).',
  spl_note:'음압 레벨 = 20 log10(|p| / (√2 · 20 µPa)) dB: |p|는 진폭이며, 레벨은 실효값 20 µPa 기준입니다.',
  convention:'복소값은 exp(−iωt) 규약을 따릅니다.',mixed:'비교는 같은 종류의 실행 둘을 받습니다.',
  magnetostatics:'정자기 (3D)',eddy:'와전류 (3D)',piezo_modes:'압전 모드 (3D)',piezo_harmonic:'압전 응답 (3D)',
  add_magnetostatics:'정자기 추가',add_eddy:'와전류 추가',add_piezo_modes:'압전 모드 추가',add_piezo_harmonic:'압전 응답 추가',
  conductor:'도체',conductors:'도체들',region:'영역',terminals:'단자 (들어감, 나감)',no_magnetic_port:'미설정: 코일이나 도체를 추가하세요',
  remanence:'잔류 자속 밀도 B_r',bh_model:'B-H 곡선 (Fröhlich)',initial_permeability:'초기 비투자율 μi',
  saturation:'포화 자속 밀도 B_s',bh_table:'B-H 표 (적힌 대로 유지)',other_faces_natural:'나머지 바깥 면은 자연 경계입니다 (n × H = 0)',
  supports:'지지',support:'지지',fixed:'고정',roller:'롤러',ground_electrodes:'접지 전극',terminal_electrode:'단자 전극',
  floating_electrodes:'부유 전극',electric_potential:'전극 전압',no_electrode:'미설정: 전극을 추가하세요',
  no_potential:'미설정: 전극 전압을 추가하세요',other_faces_free:'나머지 바깥 면은 자유이며 전하가 없습니다',tensors:'텐서는 적힌 대로 유지',
  flux_density_x:'자속 밀도 B_x',flux_density_y:'자속 밀도 B_y',flux_density_z:'자속 밀도 B_z',magnetic_field:'자기장 |H|',current_density:'전류 밀도 |J|',
  joule_density:'줄 발열 밀도',piezo_shape:'모드 형상 |u|',piezo_shape_x:'모드 형상 u_x',piezo_shape_y:'모드 형상 u_y',
  piezo_shape_z:'모드 형상 u_z',displacement:'변위 |u|',potential_magnitude:'전위 |φ|',potential_phase:'φ 위상',
  flux_linkage:'쇄교 자속',magnetic_energy:'자기 에너지',coenergy:'자기 공에너지',newton:'뉴턴 반복 수',
  newton_residual:'뉴턴 상대 잔차',impedance_z:'임피던스 Z',resistance_matrix:'저항 R',inductance_matrix:'인덕턴스 L',
  resonant:'공진 f_r',antiresonant:'반공진 f_a',coupling:'결합 계수 k²',pairing:'짝짓기',mac:'모드 일치도 MAC',residual:'상대 잔차',
  admittance:'어드미턴스 Y',driven_electrode:'구동 전극',largest_u:'최대 |u|',no_admittance:'어드미턴스 없음 (구동 전극이 하나가 아님)',
  run_magnetostatics:'정자기 · |B|',run_eddy:'와전류 · Z · |B|',run_piezo_modes:'압전 모드 · f_r, f_a',
  run_piezo_harmonic:'압전 응답 · Y',shape_relative:'형상은 상대값(질량 정규화)이며 변형된 표면에 그립니다.',
 topology:'위상 최적화 (3D)',add_topology:'위상 최적화 추가',narrow_duct:'좁은 관',narrow_ducts:'좁은 관들',
  cross_section:'단면',circle:'원',slit:'슬릿',duct_radius:'반지름',duct_gap:'틈 (전체 폭)',
  dynamic_viscosity:'점성 계수 η',specific_heat:'비열 c_p',effective_density:'유효 밀도 ρ_eff',
  effective_bulk_modulus:'유효 체적 탄성률 K_eff',traction:'표면력',body_force:'체적력 밀도',
  volume_fraction:'부피 비율',filter_radius:'필터 반지름',optimizer:'최적화기',penalization:'벌칙 지수 p',
  minimum_stiffness:'최소 강성 비',move_limit:'이동 한계',relative_tolerance:'상대 허용 오차',
  iteration_limit:'반복 한도',no_support:'미설정: 고정 지지를 추가하세요',no_load:'미설정: 표면력이나 체적력을 추가하세요',
  filtered_density:'밀도 ρ',design_density:'설계 변수 x',displacement_final:'최종 설계의 |u|',
  compliance:'순응도',initial_compliance:'시작 순응도',updates:'갱신 횟수',stopped:'멈춘 이유',
  final_volume:'최종 부피 비율',last_update:'마지막 갱신의 최대 변화',largest_u:'최대 |u|',
  run_topology:'위상 최적화 · ρ',topology_note:'ρ는 필터한 밀도입니다: 0은 빈 곳, 1은 고체, 그 사이는 회색입니다. 수렴은 순응도로도 판단하세요.',
  other_faces_traction_free:'나머지 바깥 면은 표면력이 없습니다',solid_kept:'E와 ν는 재료에서',
  conjugate:'공액 열전달 (3D)',run_conjugate:'공액 열전달 · T',navier_stokes:'나비에–스토크스',stokes:'스토크스',
  supg:'SUPG 안정화',none:'안정화 없음',other_faces_insulated:'나머지 바깥 면은 단열된 벽입니다',
  no_inlet:'미설정: flow 블록에 지정 속도가 필요합니다',no_fixed_temperature:'고정 온도 없음: 입구에 하나가 필요합니다',
  conjugate_velocity:'지정 속도',heat_source:'열원 밀도',flow_speed:'유속 |u|',tmean:'평균 T',
  mixing_cup:'혼합 평균 온도:',solid_to_fluid:'유체로 가는 열:',pressure_drop:'압력 강하',
  energy_balance:'상대 에너지 수지',cell_peclet:'최대 셀 페클레 수',warning:'경고',
  moving:'움직이는 도체 (3D)',run_moving:'움직이는 도체 · |B|',conductor_speed:'도체 속력 |v|',
  magnetic_peclet:'자기 페클레 수',motion_body:'움직이는 몸',translation:'병진',rotation:'회전',
  lorentz_force:'로런츠 힘',lorentz_torque:'로런츠 토크',body_loss:'손실',conductor_loss:'도체 손실',
  peclet_max:'최대 요소 페클레 수',skin_cells:'표피층 (셀)',flux_wall_exits:'자속 벽 출구 (면)',
  wall_image:'벽의 상 χ(ρ/d)²',formulation:'정식화',flux_walls:'자속 벽',other_faces_natural:'나머지 바깥 면은 자연 조건(n × H = 0)입니다',
  applied_field:'거는 자속 밀도',edges:'변',scope:'범위',acknowledged:'인정함',
  moving_file:'이 페이지는 움직이는 도체 문서를 보여 주고 실행합니다. 키는 파일에 쓰고(열기 또는 예제) 다시 여세요.',
  conjugate_file:'이 페이지는 공액 열전달 문서를 보여 주고 실행합니다. 키는 파일에 쓰고(열기 또는 예제) 다시 여세요.',
  stokes3d:'스토크스 유동 (3D)',navier_stokes3d:'나비에–스토크스 유동 (3D)',add_stokes3d:'스토크스 유동 추가',
  add_navier_stokes3d:'나비에–스토크스 유동 추가',flow_type:'유형',prescribed_velocity:'속도',no_velocity:'미설정: 속도를 추가하세요(벽은 0, 0, 0)',
  other_faces_stress_free:'나머지 바깥 면은 응력이 없습니다(유체가 지나갈 수 있음)',first_holds:'먼저 쓴 것이 공유 모서리에서 우선',
  speed:'속력 |u|',velocity_x:'속도 u_x',velocity_y:'속도 u_y',velocity_z:'속도 u_z',flow_pressure:'압력 p',
  run_flow:'유동 · |u|',flow_rate:'유량(바깥 방향)',force_on_fluid:'유체가 받는 힘',mass_balance:'질량 수지',
  force_balance:'힘의 균형(체적력 포함)',pressure_range:'압력',pressure_gauge:'압력 기준',
  dissipation:'점성 소산',split_tetrahedra:'나눈 모서리 사면체',newton_steps:'뉴턴 반복',
  last_residual:'마지막 뉴턴 잔차',largest_speed:'최대 |u|',estimate:'풀기 전 추정',about_forces:'힘에 대해',
 })});
const W=STRINGS.en;
const isObject=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const copy=x=>JSON.parse(JSON.stringify(x));
const fail=m=>{throw new Error(m);};
const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const entryOf=doc=>{const list=isObject(doc?.physics)?Object.values(doc.physics).filter(isObject):[];return list.length===1?list[0]:null;};
const keyOf=doc=>{const p=doc?.physics;const keys=isObject(p)?Object.keys(p).filter(k=>isObject(p[k])):[];return keys.length===1?keys[0]:null;};
/** The electromagnetic or acoustic entry of the document, or null. */
export const waveOf=doc=>{const e=entryOf(doc);return e&&WAVE_KINDS.includes(e.type)?e:null;};
export const kindName=type=>({[DRIVEN]:W.driven,[INDUCTION]:W.induction,[PRESSURE]:W.pressure,[AMODES]:W.modes,
 [MAGNETOSTATICS]:W.magnetostatics,[EDDY]:W.eddy,[PIEZO_MODES]:W.piezo_modes,[PIEZO_HARMONIC]:W.piezo_harmonic,
 [TOPOLOGY]:W.topology,[CONJUGATE]:W.conjugate,
  [STOKES3D]:W.stokes3d,[NAVIER_STOKES3D]:W.navier_stokes3d,[MOVING]:W.moving,[ROTATING]:rotatingName()})[type]??moistureName(type)??cellName(type);
export const isWaveRecord=r=>WAVE_RECORDS.includes(r?.result);

// ---- adding and removing a kind --------------------------------------------------------------------

const DEFAULTS=Object.freeze({
 [DRIVEN]:()=>({type:DRIVEN,frequency:'10 GHz',ports:[]}),
 [INDUCTION]:()=>({type:INDUCTION,frequency:'50 kHz',coils:{}}),
 [PRESSURE]:()=>({type:PRESSURE,frequency:'500 Hz'}),
 [AMODES]:()=>({type:AMODES,mode_count:6}),
 [MAGNETOSTATICS]:()=>({type:MAGNETOSTATICS}),
 [EDDY]:()=>({type:EDDY,frequency:'50 Hz'}),
 [PIEZO_MODES]:()=>({type:PIEZO_MODES,mode_count:6}),
 [PIEZO_HARMONIC]:()=>({type:PIEZO_HARMONIC,frequency:'1 kHz'}),
 [TOPOLOGY]:()=>({type:TOPOLOGY,volume_fraction:0.3}),
 [STOKES3D]:()=>({type:STOKES3D,prescribed_velocity:{}}),
 [NAVIER_STOKES3D]:()=>({type:NAVIER_STOKES3D,prescribed_velocity:{}}),
 [MOISTURE]:()=>({type:MOISTURE,initial_relative_humidity:'0 %'}),
 [HYGROTHERMAL]:()=>({type:HYGROTHERMAL,initial_relative_humidity:'0 %'})});
// the diffusion both moisture kinds solve: kept when one takes the place of the other
const MOISTURE_SHARED=Object.freeze(['initial_relative_humidity','prescribed_relative_humidity']);
/** Add one of the kinds in place of the model's physics entry: {doc, notice}; a document already of the kind
 * is returned as it is. */
export function addWave(doc,type){
 if(!(type in DEFAULTS))fail(`Not a kind this page adds: ${type}.`);   // conjugate heat and the moisture kinds are opened from files   // the moisture kinds and a spinning component are opened from files
 if(entryOf(doc)?.type===type)return {doc,notice:null};
 refuseSwitch(doc,type);
 const out=copy(doc),old=entryOf(doc);
 if(isMoistureKind(type)&&isMoistureKind(old?.type)){
  const entry={type},lost=k=>k!=='type'&&entry[k]===undefined;
  // the axes also turn a D of three values: dropping them would change the diffusion without a word
  const turned=type===HYGROTHERMAL||Object.values(doc.materials||{}).some(m=>Array.isArray(m?.diffusion_coefficient));
  for(const k of [...MOISTURE_SHARED,...(turned?['material_axes']:[])])if(old[k]!==undefined)entry[k]=copy(old[k]);
  out.physics={[keyOf(doc)]:entry};
  return {doc:out,notice:Object.keys(old).some(lost)?W.removed:null};
 }
 out.physics={[ENTRY_KEY[type]]:DEFAULTS[type]()};
 return {doc:out,notice:old!==null?W.removed:null};
}
/** Remove the kind's entry: it goes, and physics when it is empty. */
export function removeWave(doc){
 const key=keyOf(doc),e=waveOf(doc);
 if(!e)return {doc,notice:null};
 const out=copy(doc);delete out.physics[key];
 if(!Object.keys(out.physics).length)delete out.physics;
 return {doc:out,notice:`${kindName(e.type)}: removed; Undo restores it.`};
}
function withEntry(doc,types,what){
 const e=waveOf(doc);if(!e||!types.includes(e.type))fail(`Add ${types.map(kindName).join(' or ')} first (${what}).`);
 const out=copy(doc);return {out,e:out.physics[keyOf(out)]};
}

// ---- values as the document writes them ------------------------------------------------------------

const NUMBER=String.raw`[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?`;
const QNUM=new RegExp(String.raw`^\s*(${NUMBER})\s*(\S.*)?$`);
// units the document reader takes (tests/simcase/test_studio_model3d_units.py)
const UNITS=Object.freeze({
 frequency:unitsOf(['frequency'],['Hz','kHz','MHz','GHz']),
 length:unitsOf(['length','position','filter_radius'],['m','mm','um','cm','nm']),
 current:unitsOf(['current'],['A','mA','kA']),
 temperature:unitsOf(['prescribed_temperature','ambient_temperature'],['K']),
 conductivity:unitsOf(['electrical_conductivity'],['S/m','MS/m']),
 thermal:unitsOf(['thermal_conductivity'],['W/(m K)']),
 flux:unitsOf(['inward_heat_flux'],['W/m^2','kW/m^2']),
 htc:unitsOf(['heat_transfer_coefficient'],['W/(m^2 K)']),
 speed:unitsOf(['speed_of_sound'],['m/s']),
 density:unitsOf(['mass_density'],['kg/m^3','g/cm^3']),
 pressure:unitsOf(['prescribed_acoustic_pressure'],['Pa','kPa']),
 velocity:unitsOf(['outward_normal_velocity'],['m/s','mm/s']),
 impedance:unitsOf(['specific_acoustic_impedance'],['Pa s/m']),
 flux_density:unitsOf(['saturation_flux_density','remanent_flux_density'],['T','mT']),
 viscosity:unitsOf(['dynamic_viscosity'],['Pa s']),
 flow_viscosity:unitsOf(['dynamic_viscosity'],['Pa s']),
 flow_stress:unitsOf(['traction'],['Pa','kPa','MPa']),
 heat_capacity:unitsOf(['specific_heat_capacity'],['J/(kg K)','kJ/(kg K)']),
 stress:unitsOf(['traction'],['Pa','kPa','MPa','GPa']),
 force_density:unitsOf(['body_force_density'],['N/m^3','kN/m^3']),
 voltage:unitsOf(['electric_potential'],['V','mV','kV'])});
const SPELLINGS=Object.freeze({'W/(m·K)':'W/(m K)','W/m²':'W/m^2','kW/m²':'kW/m^2','W/(m² K)':'W/(m^2 K)','W/(m²·K)':'W/(m^2 K)',
 'kg/m³':'kg/m^3','g/cm³':'g/cm^3','Pa·s/m':'Pa s/m','Pa·s':'Pa s','mPa·s':'mPa s','J/(kg·K)':'J/(kg K)',
 'kJ/(kg·K)':'kJ/(kg K)','µm':'um','°C':'degC','N/m³':'N/m^3','kN/m³':'kN/m^3'});
/** A quantity as the document writes it ("<number> <unit>") and its SI value: {text, si, value, unit}. */
function quantity(raw,kind,what,{sign='positive',unit=null}={}){
 const m=QNUM.exec(String(raw??''));
 const example=`${what === W.frequency ? '10' : '1'} ${unit??Object.keys(UNITS[kind])[0]}`;
 if(!m)fail(`Enter ${what.toLowerCase()} as a number and a unit such as ${example}.`);
 const v=Number(m[1]);if(!Number.isFinite(v))fail(`${m[1]} is not a finite number.`);
 const u=(m[2]===undefined?unit??Object.keys(UNITS[kind])[0]:SPELLINGS[m[2].trim()]??m[2].trim());
 if(!(u in UNITS[kind]))fail(`${u} is not a unit of ${what.toLowerCase()} (${Object.keys(UNITS[kind]).join(', ')}).`);
 const si=inSi(v,u);
 if(sign==='positive'&&!(si>0))fail(u==='degC'?`${what} must be above absolute zero.`:`${what} must be positive.`);
 if(sign==='nonnegative'&&si<0)fail(`${what} must not be negative.`);
 return {text:`${writtenNumber(m[1])} ${u}`,si,value:v,unit:u};
}
const NAMES=/^[A-Za-z_][A-Za-z0-9_.\-]*$/;
/** Boundary names, comma or space separated, each once. */
function names(raw,what,{atLeastOne=false}={}){
 const list=String(raw??'').split(/[\s,]+/).filter(Boolean);
 if(atLeastOne&&!list.length)fail(`Name at least one ${what} (a boundary name).`);
 const seen=new Set();
 for(const n of list){
  if(!NAMES.test(n))fail(`${n} is not a boundary name.`);
  if(seen.has(n))fail(`${n} is listed twice.`);
  seen.add(n);
 }
 return list;
}
/** The materials the component names (features, layers and the background), in that order. */
export function usedMaterials(doc){
 const comps=Object.values(doc?.geometry?.components||{}),out=[];
 for(const c of comps){
  const bg=isObject(c.background)?c.background.material:null;
  for(const f of c.features||[]){
   if(typeof f.material==='string')out.push(f.material);
   for(const l of f.layers||[])if(typeof l.material==='string')out.push(l.material);
  }
  if(typeof bg==='string')out.push(bg);
 }
 return [...new Set(out)].filter(n=>!n.startsWith('physmat:'));
}
function material(out,name){
 if(!isObject(out.materials))out.materials={};
 if(!isObject(out.materials[name])){
  if(!usedMaterials(out).includes(name))fail(`No material ${name}.`);
  out.materials[name]={};
 }
 return out.materials[name];
}

// ---- setters -----------------------------------------------------------------------------------------

/** The frequency: one value (Driven guide, Induction heating, Eddy currents) or a list (Acoustic pressure,
 * Piezoelectric response; 1 to 100), in Hz, kHz, MHz or GHz; a list is written as {unit, values}. Positive; the
 * piezoelectric response also takes 0 Hz (the static solve). */
export function setFrequency(doc,raw){
 const {out,e}=withEntry(doc,[DRIVEN,INDUCTION,PRESSURE,EDDY,PIEZO_HARMONIC],'frequency');
 const text=String(raw??'').trim(),m=new RegExp(String.raw`^((?:${NUMBER})(?:\s*,\s*(?:${NUMBER}))*)\s*([A-Za-z]+)?$`).exec(text);
 if(!m)fail('Enter the frequency as a positive number and a unit, such as 10 GHz; Acoustic pressure takes a list such as 200, 300, 343 Hz.');
 const values=m[1].split(/\s*,\s*/),unit=m[2]??'Hz';
 if(!(unit in UNITS.frequency))fail(`${unit} is not a unit of frequency (${Object.keys(UNITS.frequency).join(', ')}).`);
 const zero=e.type===PIEZO_HARMONIC;
 for(const v of values){const x=Number(v);if(!Number.isFinite(x))fail(`${v} is not a finite number.`);
  if(zero?x<0:!(x>0))fail(zero?'A frequency must not be negative.':'A frequency must be positive.');}
 if(values.length>1&&e.type!==PRESSURE&&e.type!==PIEZO_HARMONIC)fail(`${kindName(e.type)} takes one frequency.`);
 if(values.length>MAXIMUM_FREQUENCIES)fail(`At most ${MAXIMUM_FREQUENCIES} frequencies.`);
 e.frequency=values.length===1?`${writtenNumber(values[0])} ${unit}`:{unit,values:values.map(Number)};
 return out;
}
/** The ports of a driven guide, in order: one or more boundary names, each once, none also absorbing. */
export function setPorts(doc,raw){
 const {out,e}=withEntry(doc,[DRIVEN],'ports');
 const list=names(raw,'port',{atLeastOne:true});
 for(const n of list)if((e.absorbing||[]).includes(n))fail(`${n} is also an absorbing face; give each face one condition.`);
 e.ports=list;return out;
}
/** The absorbing faces of a driven guide (empty: none, the key removed). */
export function setAbsorbing(doc,raw){
 const {out,e}=withEntry(doc,[DRIVEN],'absorbing faces');
 const list=names(raw,'absorbing face');
 for(const n of list)if((e.ports||[]).includes(n))fail(`${n} is also a port; give each face one condition.`);
 if(list.length)e.absorbing=list;else delete e.absorbing;
 return out;
}
/** The matched layer of a driven guide as the field writes it: "z1 15 mm, x0 10 mm"; '' without one. */
export const matchedLayerText=e=>Object.entries(e?.pml?.pml_thickness||{}).map(([side,t])=>`${side} ${typeof t==='string'?t:t?.value??''}`).join(', ');
/** The matched layer of a driven guide: sides of the domain and thicknesses (empty: none, the key removed). A thickness that stays
 * as written keeps its form. */
export function setMatchedLayer(doc,raw){
 const {out,e}=withEntry(doc,[DRIVEN],'matched layer'),text=String(raw??'').trim(),old=e.pml?.pml_thickness||{},widths={};
 if(!text){delete e.pml;return out;}
 for(const part of text.split(',')){
  const m=new RegExp(String.raw`^\s*([xyz][01])\s*[:=]?\s+(${NUMBER})\s*([A-Za-z]+)\s*$`).exec(part);
  if(!m)fail('Give a side of the domain (x0, x1, y0, y1, z0, z1) and a thickness with its unit, such as z1 15 mm, x0 10 mm.');
  if(m[1] in widths)fail(`${m[1]} is listed twice.`);
  if(!(Number(m[2])>0))fail('A thickness must be positive.');
  const same=old[m[1]],written=typeof same==='string'?same:same?.value,next=`${writtenNumber(m[2])} ${m[3]}`;
  widths[m[1]]=typeof written==='string'&&written.replace(/\s+/g,'')===next.replace(/\s+/g,'')?same:next;
 }
 e.pml={...(e.pml||{}),pml_thickness:widths};return out;
}
/** The element order of a driven guide or a piezoelectric kind: 1 or 2 (empty: the default, 1, the key removed). */
export function setElementOrder(doc,raw){
 const {out,e}=withEntry(doc,[DRIVEN,...PIEZO],'element order');
 const t=String(raw??'').trim();
 if(t==='')delete e.element_order;
 else if(t==='1'||t==='2')e.element_order=Number(t);
 else fail('The element order is 1 or 2.');
 return out;
}
const COMPLEX=new RegExp(String.raw`^\s*(${NUMBER})\s*(?:([+-])\s*((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)?\s*[ij])?\s*$`);
/** A material's relative permittivity for a driven guide: "2.2", or "2.2 + 0.02i" with Im ≥ 0 (a passive loss
 * under exp(−iωt)); written as a number when Im is 0, else as {re, im}. Empty removes it (εr = 1). */
export function setPermittivity(doc,name,raw){
 const {out}=withEntry(doc,[DRIVEN],'relative permittivity');
 const text=String(raw??'').trim(),m=mat=>material(out,mat);
 if(text===''){const r=m(name);delete r.relative_permittivity;return out;}
 const c=COMPLEX.exec(text);
 if(!c)fail('Enter εr as a number or as re + im i, such as 2.2 + 0.02i.');
 const re=Number(c[1]),im=c[2]===undefined?0:Number(`${c[2]}${c[3]??'1'}`);
 if(!Number.isFinite(re)||!Number.isFinite(im))fail(`${text} is not a finite number.`);
 if(!(re>0))fail('The real part of εr must be positive.');
 if(im<0)fail('Im εr must not be negative: the guide solver is passive (a loss has Im εr ≥ 0 under exp(−iωt)).');
 m(name).relative_permittivity=im===0?re:{re,im};
 return out;
}
const MATERIAL_KEYS=Object.freeze({
 electrical_conductivity:{kinds:[INDUCTION,EDDY],kind:'conductivity',what:W.conductivity,sign:'nonnegative'},
 relative_permeability:{kinds:COIL_KINDS,number:true,what:W.permeability,sign:'positive'},
 thermal_conductivity:{kinds:[INDUCTION,PRESSURE],kind:'thermal',what:W.thermal_conductivity,sign:'positive'},
 dynamic_viscosity:{kinds:[PRESSURE],kind:'viscosity',what:W.dynamic_viscosity,sign:'positive',
  flow:{kinds:FLOW,kind:'flow_viscosity'}},   // 3D flow reads Pa s only
 specific_heat_capacity:{kinds:[PRESSURE],kind:'heat_capacity',what:W.specific_heat,sign:'positive'},
 speed_of_sound:{kinds:[PRESSURE,AMODES],kind:'speed',what:W.speed_of_sound,sign:'positive'},
 mass_density:{kinds:[PRESSURE,AMODES,...PIEZO,NAVIER_STOKES3D],kind:'density',what:W.mass_density,sign:'positive'}});
/** A material's value for the kind: σ (S/m, ≥ 0), μr (a number > 0), k (W/(m K), > 0), c (m/s, > 0) or ρ (kg/m^3,
 * > 0). Empty removes it (the engine's default applies, or it refuses by name). */
export function setMaterialValue(doc,name,key,raw){
 let spec=MATERIAL_KEYS[key];if(!spec)fail(`Not a material value of these kinds: ${key}.`);
 if(spec.flow&&isFlowKind(waveOf(doc)?.type))spec={...spec,...spec.flow};
 const {out}=withEntry(doc,spec.kinds,spec.what);
 const text=String(raw??'').trim(),r=material(out,name);
 if(text===''){delete r[key];return out;}
 if(spec.number){
  const v=Number(text);if(!new RegExp(`^${NUMBER}$`).test(text)||!Number.isFinite(v))fail(`Enter ${spec.what} as a number, such as 1.`);
  if(!(v>0))fail(`${spec.what} must be positive.`);
  r[key]=v;return out;
 }
 r[key]=quantity(text,spec.kind,spec.what,{sign:spec.sign}).text;
 return out;
}
const COIL_FIELDS=Object.freeze(['center','inner_radius','outer_radius','zmin','zmax','turns','current']);
/** Add a solenoid coil (a name not yet used) with its values: {center: "x, y", inner_radius, outer_radius, zmin,
 * zmax, turns, current}. Induction heating, Magnetostatics and Eddy currents. */
export function addCoil(doc,name,values){
 const {out,e}=withEntry(doc,COIL_KINDS,'coil');
 if(!/^[A-Za-z_][A-Za-z0-9_]*$/.test(String(name??'')))fail('Name the coil with letters, digits and _, such as coil1.');
 if(isObject(e.coils?.[name]))fail(`There is already a coil ${name}.`);
 const coil={type:'solenoid'};
 for(const k of COIL_FIELDS)coil[k]=coilValue(k,values?.[k]);
 checkCoil(coil);
 if(!isObject(e.coils))e.coils={};
 e.coils[name]=coil;return out;
}
function coilValue(key,raw){
 if(key==='center'){
  const parts=String(raw??'').split(',').map(s=>s.trim());
  if(parts.length!==2||parts.some(p=>!p))fail('Enter the centre as x, y, such as 0 mm, 0 mm.');
  return parts.map((p,k)=>quantity(p,'length',`Centre ${'xy'[k]}`,{sign:'any',unit:'mm'}).text);
 }
 if(key==='turns'){
  const t=String(raw??'').trim();
  if(!/^\d+$/.test(t)||!(Number(t)>=1)||Number(t)>MAXIMUM_TURNS)fail(`The turns are a whole number from 1 to ${MAXIMUM_TURNS.toLocaleString('en-US')}.`);
  return Number(t);
 }
 if(key==='current')return quantity(raw,'current',W.current,{sign:'any'}).text;
 const what={inner_radius:W.inner_radius,outer_radius:W.outer_radius,zmin:W.zmin,zmax:W.zmax}[key];
 return quantity(raw,'length',what,{sign:key.endsWith('radius')?'nonnegative':'any',unit:'mm'}).text;
}
const metres=t=>quantity(t,'length','length',{sign:'any'}).si;
function checkCoil(c){
 if(metres(c.inner_radius)>=metres(c.outer_radius))fail('A coil\'s inner radius must be below its outer radius.');
 if(metres(c.zmin)>=metres(c.zmax))fail('A coil\'s z from must be below its z to.');
}
/** One value of a coil: center, inner_radius, outer_radius, zmin, zmax, turns or current. */
export function setCoilValue(doc,name,key,raw){
 const {out,e}=withEntry(doc,COIL_KINDS,'coil');
 const coil=e.coils?.[name];if(!isObject(coil))fail(`No coil ${name}.`);
 if(!COIL_FIELDS.includes(key))fail(`Not a coil value: ${key}.`);
 coil[key]=coilValue(key,raw);checkCoil(coil);
 return out;
}
export function removeCoil(doc,name){
 const {out,e}=withEntry(doc,COIL_KINDS,'coil');
 if(!isObject(e.coils?.[name]))fail(`No coil ${name}.`);
 delete e.coils[name];
 if(MAGNETIC.includes(e.type)&&!Object.keys(e.coils).length)delete e.coils;   // a magnetic kind's port keys go when empty
 return out;
}
/** The flux walls of an induction or magnetic model (empty: none, the key removed). */
export function setFluxWalls(doc,raw){
 const {out,e}=withEntry(doc,COIL_KINDS,'flux walls');
 const list=names(raw,'flux wall');
 if(list.length)e.flux_walls=list;else delete e.flux_walls;
 return out;
}
const CONDITIONS=Object.freeze({
 prescribed_temperature:{kinds:[INDUCTION],kind:'temperature',what:W.fixed_temperature,sign:'positive'},
 inward_heat_flux:{kinds:[INDUCTION],kind:'flux',what:W.inward_heat_flux,sign:'any'},
 prescribed_acoustic_pressure:{kinds:[PRESSURE,AMODES],kind:'pressure',what:W.prescribed_pressure,sign:'any'},
 outward_normal_velocity:{kinds:[PRESSURE],kind:'velocity',what:W.normal_velocity,sign:'any'},
 specific_acoustic_impedance:{kinds:[PRESSURE],kind:'impedance',what:W.impedance,sign:'positive'}});
/** A boundary condition on a boundary name: a fixed temperature, an inward heat flux, a prescribed acoustic pressure
 * (Acoustic modes: 0 only), an outward normal velocity or a specific acoustic impedance. */
export function setCondition(doc,key,boundary,raw){
 const spec=CONDITIONS[key];if(!spec)fail(`Not a boundary condition of these kinds: ${key}.`);
 const {out,e}=withEntry(doc,spec.kinds,spec.what);
 const b=names(boundary,'boundary',{atLeastOne:true});if(b.length!==1)fail('Name one boundary.');
 const q=quantity(raw,spec.kind,spec.what,{sign:spec.sign});
 if(e.type===AMODES&&q.si!==0)fail('Acoustic modes take a zero pressure only (a pressure-release face).');
 if(!isObject(e[key]))e[key]={};
 e[key][b[0]]=q.text;return out;
}
/** Convection on a boundary: a heat transfer coefficient (W/(m^2 K), > 0) and an ambient temperature (K, > 0). */
export function setConvection(doc,boundary,h,ambient){
 const {out,e}=withEntry(doc,[INDUCTION],'convection');
 const b=names(boundary,'boundary',{atLeastOne:true});if(b.length!==1)fail('Name one boundary.');
 const ht=quantity(h,'htc',W.heat_transfer_coefficient),t=quantity(ambient,'temperature',W.ambient_temperature);
 if(!isObject(e.convection))e.convection={};
 e.convection[b[0]]={heat_transfer_coefficient:ht.text,ambient_temperature:t.text};
 return out;
}
/** Remove a boundary condition (or convection) of a boundary; the key goes when it is empty. */
export function removeCondition(doc,key,boundary){
 const {out,e}=withEntry(doc,WAVE_KINDS,'boundary condition');
 if(!isObject(e[key])||e[key][boundary]===undefined)fail(`No ${key} on ${boundary}.`);
 delete e[key][boundary];if(!Object.keys(e[key]).length)delete e[key];
 return out;
}
// ---- M2: conductors, magnet and B-H materials, supports and electrodes ------------------------------------------

const CONDUCTOR_FIELDS=Object.freeze(['region','terminals','current']);
function conductorValue(key,raw){
 if(key==='region'){const r=String(raw??'').trim();if(!NAMES.test(r))fail('Name the conductor\'s region by its feature id, such as rod.');return r;}
 if(key==='terminals'){
  const list=String(raw??'').split(/[\s,]+/).filter(Boolean);
  for(const n of list)if(!NAMES.test(n))fail(`${n} is not a boundary name.`);
  if(list.length!==2||list[0]===list[1])fail('A conductor takes two distinct terminal boundaries, the inflow then the outflow, such as rod.bottom, rod.top.');
  return list;
 }
 if(key==='current')return quantity(raw,'current',W.current).text;
 fail(`Not a conductor value: ${key}.`);
}
/** Add a solid conductor (a name not yet used): {region, terminals: "in, out", current (A, > 0)}. Magnetostatics and
 * Eddy currents; its terminals must lie on flux walls (the engine checks after meshing). */
export function addConductor(doc,name,values){
 const {out,e}=withEntry(doc,MAGNETIC,'conductor');
 if(!/^[A-Za-z_][A-Za-z0-9_]*$/.test(String(name??'')))fail('Name the conductor with letters, digits and _, such as inner.');
 if(isObject(e.conductors?.[name]))fail(`There is already a conductor ${name}.`);
 const c={};for(const k of CONDUCTOR_FIELDS)c[k]=conductorValue(k,values?.[k]);
 if(!isObject(e.conductors))e.conductors={};
 e.conductors[name]=c;return out;
}
/** One value of a conductor: region, terminals or current. */
export function setConductorValue(doc,name,key,raw){
 const {out,e}=withEntry(doc,MAGNETIC,'conductor');
 const c=e.conductors?.[name];if(!isObject(c))fail(`No conductor ${name}.`);
 if(!CONDUCTOR_FIELDS.includes(key))fail(`Not a conductor value: ${key}.`);
 c[key]=conductorValue(key,raw);return out;
}
export function removeConductor(doc,name){
 const {out,e}=withEntry(doc,MAGNETIC,'conductor');
 if(!isObject(e.conductors?.[name]))fail(`No conductor ${name}.`);
 delete e.conductors[name];if(!Object.keys(e.conductors).length)delete e.conductors;
 return out;
}
/** A material's remanent flux density for Magnetostatics: "x, y, z" in T or mT (a linear permanent magnet whose
 * recoil permeability is μr); empty removes it. */
export function setRemanence(doc,name,raw){
 const {out}=withEntry(doc,[MAGNETOSTATICS],W.remanence);
 const text=String(raw??'').trim(),r=material(out,name);
 if(text===''){delete r.remanent_flux_density;return out;}
 const parts=text.split(',').map(p=>p.trim());
 if(parts.length!==3||parts.some(p=>!p))fail('Enter B_r as three components x, y, z, such as 0 T, 0 T, 1.2 T.');
 r.remanent_flux_density=parts.map((p,k)=>quantity(p,'flux_density',`B_r ${'xyz'[k]}`,{sign:'any',unit:'T'}).text);
 return out;
}
/** A material's Fröhlich B-H curve for Magnetostatics: {initial_relative_permeability (a number > 1),
 * saturation_flux_density (T, > 0)}; both empty remove it. A table curve is kept as written (not edited here). */
export function setBhModel(doc,name,values){
 const {out}=withEntry(doc,[MAGNETOSTATICS],W.bh_model);
 const r=material(out,name),mu=String(values?.initial_relative_permeability??'').trim(),bs=String(values?.saturation_flux_density??'').trim();
 if(isObject(r.bh_model)&&r.bh_model.type==='table')fail(`${name} has a B-H table, kept as written; edit it in the file.`);
 if(mu===''&&bs===''){delete r.bh_model;return out;}
 const v=Number(mu);
 if(!new RegExp(`^${NUMBER}$`).test(mu)||!Number.isFinite(v))fail(`Enter ${W.initial_permeability} as a number, such as 1000.`);
 if(!(v>1))fail(`${W.initial_permeability} must be above 1.`);
 const b=quantity(bs,'flux_density',W.saturation,{unit:'T'});
 r.bh_model={type:'frohlich',initial_relative_permeability:v,saturation_flux_density:b.text};
 return out;
}
const SUPPORTS=Object.freeze(['fixed','roller']);
/** A support of a piezoelectric kind on a boundary: fixed or roller; of Topology optimization: fixed only. Empty
 * removes it. */
export function setSupport(doc,boundary,raw){
 const {out,e}=withEntry(doc,[...PIEZO,TOPOLOGY],W.support);
 const b=names(boundary,'boundary',{atLeastOne:true});if(b.length!==1)fail('Name one boundary.');
 const t=String(raw??'').trim().toLowerCase();
 if(t===''){if(isObject(e.supports))delete e.supports[b[0]];if(isObject(e.supports)&&!Object.keys(e.supports).length)delete e.supports;return out;}
 if(!SUPPORTS.includes(t))fail('A support is fixed or roller.');
 if(e.type===TOPOLOGY&&t!=='fixed')fail('Topology optimization (3D) takes fixed supports only (the engine holds every component of a support at zero).');
 if(!isObject(e.supports))e.supports={};
 e.supports[b[0]]=t;return out;
}
const electrodesOf=e=>({ground:e.ground_electrodes||[],terminal:typeof e.terminal_electrode==='string'?[e.terminal_electrode]:[],
 floating:e.floating_electrodes||[],driven:Object.keys(isObject(e.electric_potential)?e.electric_potential:{})});
const ELECTRODE_WORDS=Object.freeze({ground:'a ground electrode',terminal:'the terminal electrode',floating:'a floating electrode',driven:'an electrode with a voltage'});
function electrodeClash(e,list,role){
 const now=electrodesOf(e);
 for(const n of list)for(const [other,names] of Object.entries(now))
  if(other!==role&&names.includes(n))fail(`${n} is already ${ELECTRODE_WORDS[other]}; a boundary is one electrode.`);
}
/** The ground electrodes of Piezoelectric modes (0 V in both solves): boundary names, each once; empty removes them. */
export function setGroundElectrodes(doc,raw){
 const {out,e}=withEntry(doc,[PIEZO_MODES],W.ground_electrodes);
 const list=names(raw,'ground electrode');electrodeClash(e,list,'ground');
 if(list.length)e.ground_electrodes=list;else delete e.ground_electrodes;
 return out;
}
/** The terminal electrode of Piezoelectric modes (shorted for f_r, open for f_a): one boundary; empty removes it. */
export function setTerminalElectrode(doc,raw){
 const {out,e}=withEntry(doc,[PIEZO_MODES],W.terminal_electrode);
 const list=names(raw,'terminal electrode');
 if(list.length>1)fail('The terminal electrode is one boundary.');
 electrodeClash(e,list,'terminal');
 if(list.length)e.terminal_electrode=list[0];else delete e.terminal_electrode;
 return out;
}
/** The floating (open-circuit) electrodes of a piezoelectric kind: boundary names, each once; empty removes them. */
export function setFloatingElectrodes(doc,raw){
 const {out,e}=withEntry(doc,PIEZO,W.floating_electrodes);
 const list=names(raw,'floating electrode');electrodeClash(e,list,'floating');
 if(list.length)e.floating_electrodes=list;else delete e.floating_electrodes;
 return out;
}
/** An electrode's voltage amplitude for the Piezoelectric response (V, mV or kV, any sign); empty removes it. */
export function setElectrodePotential(doc,boundary,raw){
 const {out,e}=withEntry(doc,[PIEZO_HARMONIC],W.electric_potential);
 const b=names(boundary,'electrode',{atLeastOne:true});if(b.length!==1)fail('Name one electrode boundary.');
 const t=String(raw??'').trim();
 if(t===''){if(isObject(e.electric_potential))delete e.electric_potential[b[0]];
  if(isObject(e.electric_potential)&&!Object.keys(e.electric_potential).length)delete e.electric_potential;return out;}
 electrodeClash(e,b,'driven');
 const q=quantity(t,'voltage',W.electric_potential,{sign:'any',unit:'V'});
 if(!isObject(e.electric_potential))e.electric_potential={};
 e.electric_potential[b[0]]=q.text;return out;
}
// ---- R12: narrow ducts (Acoustic pressure) and Topology optimization -------------------------------------------

const DUCT_SIZE=Object.freeze({circle:'radius',slit:'gap'});
/** A narrow duct of a region (Acoustic pressure): {cross_section: circle | slit, size: its radius or gap (the full
 * width), ambient_temperature}. The region's material gives η, κ and c_p (set on Materials). */
export function setNarrowDuct(doc,region,values){
 const {out,e}=withEntry(doc,[PRESSURE],W.narrow_duct);
 const r=String(region??'').trim();if(!NAMES.test(r))fail('Name the duct\'s region (its material or feature name), such as vent_air.');
 const section=String(values?.cross_section??'').trim().toLowerCase();
 if(!(section in DUCT_SIZE))fail('A narrow duct\'s cross-section is circle or slit.');
 const key=DUCT_SIZE[section],size=quantity(values?.size,'length',key==='radius'?W.duct_radius:W.duct_gap,{unit:'um'});
 const t0=quantity(values?.ambient_temperature,'temperature',W.ambient_temperature,{unit:'K'});
 if(!isObject(e.narrow_ducts))e.narrow_ducts={};
 e.narrow_ducts[r]={cross_section:section,[key]:size.text,ambient_temperature:t0.text};
 return out;
}
export function removeNarrowDuct(doc,region){
 const {out,e}=withEntry(doc,[PRESSURE],W.narrow_duct);
 if(!isObject(e.narrow_ducts?.[region]))fail(`No narrow duct in ${region}.`);
 delete e.narrow_ducts[region];if(!Object.keys(e.narrow_ducts).length)delete e.narrow_ducts;
 return out;
}
function vector3(raw,kind,what,unit){
 const parts=String(raw??'').split(',').map(p=>p.trim());
 if(parts.length!==3||parts.some(p=>!p))fail(`Enter ${what.toLowerCase()} as three components x, y, z, such as 0 ${unit}, -1 ${unit}, 0 ${unit}.`);
 return parts.map((p,k)=>quantity(p,kind,`${what} ${'xyz'[k]}`,{sign:'any',unit}).text);
}
/** A traction on a boundary (Topology optimization: Pa, kPa, MPa or GPa; 3D flow: Pa, kPa or MPa, the stress σn
 * with n out of the fluid): "x, y, z"; empty removes it. A flow boundary with a velocity takes no traction. */
export function setTraction(doc,boundary,raw){
 const {out,e}=withEntry(doc,[TOPOLOGY,...FLOW],W.traction);
 const b=names(boundary,'boundary',{atLeastOne:true});if(b.length!==1)fail('Name one boundary.');
 if(String(raw??'').trim()===''){if(isObject(e.traction))delete e.traction[b[0]];if(isObject(e.traction)&&!Object.keys(e.traction).length)delete e.traction;return out;}
 const flow=isFlowKind(e.type);
 if(flow&&e.prescribed_velocity?.[b[0]]!==undefined)fail(`${b[0]} has a velocity; a boundary takes a velocity or a traction, not both (delete its velocity first).`);
 const value=vector3(raw,flow?'flow_stress':'stress',W.traction,flow?'Pa':'MPa');
 if(!isObject(e.traction))e.traction={};
 e.traction[b[0]]=value;return out;
}
/** A prescribed velocity on a boundary (3D flow): "x, y, z" in m/s or mm/s (a wall is 0, 0, 0); empty removes it. A
 * new boundary goes last (at an edge two velocity boundaries share, the one written first holds); an edited one keeps
 * its place. A boundary with a traction takes no velocity. */
export function setFlowVelocity(doc,boundary,raw){
 const {out,e}=withEntry(doc,FLOW,W.prescribed_velocity);
 const b=names(boundary,'boundary',{atLeastOne:true});if(b.length!==1)fail('Name one boundary.');
 if(!isObject(e.prescribed_velocity))e.prescribed_velocity={};
 if(String(raw??'').trim()===''){delete e.prescribed_velocity[b[0]];return out;}
 if(e.traction?.[b[0]]!==undefined)fail(`${b[0]} has a traction; a boundary takes a velocity or a traction, not both (delete its traction first).`);
 e.prescribed_velocity[b[0]]=vector3(raw,'velocity',W.prescribed_velocity,'m/s');return out;
}
/** The type of a 3D flow entry: flow.stokes3d or flow.navier_stokes3d; the conditions and materials are kept
 * (Navier–Stokes also reads each fluid's mass density). */
export function setFlowType(doc,raw){
 const {out,e}=withEntry(doc,FLOW,W.flow_type);
 const t=String(raw??'').trim();
 if(!FLOW.includes(t))fail(`The type is ${FLOW.join(' or ')}.`);
 e.type=t;return out;
}
/** The body force density (Topology optimization, 3D flow): "x, y, z" in N/m^3; empty removes it. */
export function setBodyForce(doc,raw){
 const {out,e}=withEntry(doc,[TOPOLOGY,...FLOW],W.body_force);
 if(String(raw??'').trim()===''){delete e.body_force_density;return out;}
 e.body_force_density=vector3(raw,'force_density',W.body_force,'N/m^3');return out;
}
const TOPOLOGY_VALUES=Object.freeze({
 volume_fraction:{what:W.volume_fraction,check:v=>v>0&&v<1,words:'between 0 and 1 (both excluded)',required:true},
 filter_radius:{what:W.filter_radius,length:true,required:true},
 penalization_exponent:{what:W.penalization,check:v=>v>=1,words:'at least 1'},
 minimum_stiffness_ratio:{what:W.minimum_stiffness,check:v=>v>0&&v<1,words:'between 0 and 1 (both excluded)'},
 move_limit:{what:W.move_limit,check:v=>v>0&&v<=1,words:'above 0 and at most 1'},
 relative_tolerance:{what:W.relative_tolerance,check:v=>v>0,words:'above 0'},
 iteration_limit:{what:W.iteration_limit,whole:true,check:v=>v>=0&&v<=1000,words:'a whole number from 0 to 1000'}});
/** One value of Topology optimization: the volume fraction, the filter radius (a length) or one of the optimizer's
 * limits; empty removes an optional one (the engine's default applies). */
export function setTopologyValue(doc,key,raw){
 const spec=TOPOLOGY_VALUES[key];if(!spec)fail(`Not a value of Topology optimization: ${key}.`);
 const {out,e}=withEntry(doc,[TOPOLOGY],spec.what);
 const text=String(raw??'').trim();
 if(text===''){if(spec.required)fail(`${spec.what} is required.`);delete e[key];return out;}
 if(spec.length){e[key]=quantity(text,'length',spec.what,{unit:'m'}).text;return out;}
 const v=Number(text);
 if(!new RegExp(`^${NUMBER}$`).test(text)||!Number.isFinite(v))fail(`Enter ${spec.what} as a number.`);
 if(spec.whole&&!/^\d+$/.test(text))fail(`${spec.what} is ${spec.words}.`);
 if(!spec.check(v))fail(`${spec.what} is ${spec.words}.`);
 e[key]=v;return out;
}
/** The mode count of Acoustic modes or Piezoelectric modes: a whole number from 1 to 100. */
export function setWaveModeCount(doc,raw){
 const {out,e}=withEntry(doc,[AMODES,PIEZO_MODES],'mode count');
 const t=String(raw??'').trim();
 if(!/^\d+$/.test(t)||Number(t)<1||Number(t)>MAXIMUM_MODES)fail(`The mode count is a whole number from 1 to ${MAXIMUM_MODES}.`);
 e.mode_count=Number(t);return out;
}

// ---- the model tree -------------------------------------------------------------------------------

const frequencyWords=f=>isObject(f)?`${(f.values||[]).join(', ')} ${f.unit??''}`.trim():String(f??'');
/** The rows the engine's refusal marks, from Run's check: {path} of the check's run part. */
export function markedWaveRows(check,type=null){
 const marks=new Set(),path=check?.run?.ok===false?check.run.path||'':'';
 if(isMoistureKind(type))return markedMoistureRows(path);
 if(isCellKind(type))return markedCellRows(path);
 if(isRotating(type))return markedRotatingRows(path);
 let m=/^physics\.[^.]+\.coils\.([^.]+)/.exec(path);if(m)marks.add(`wave:coil:${m[1]}`);
 m=/^physics\.[^.]+\.conductors\.([^.]+)/.exec(path);if(m)marks.add(`wave:conductor:${m[1]}`);
 m=/^physics\.[^.]+\.(supports|electric_potential)\.([^.\[]+)/.exec(path);if(m)marks.add(`wave:${m[1]==='supports'?'support':'potential'}:${m[2]}`);
 m=/^physics\.[^.]+\.(ground_electrodes|terminal_electrode|floating_electrodes)/.exec(path);if(m)marks.add(`wave:${m[1]}`);
 m=/^physics\.[^.]+\.narrow_ducts\.([^.\[]+)/.exec(path);if(m)marks.add(`wave:narrow:${m[1]}`);
 m=/^physics\.[^.]+\.traction\.([^.\[]+)/.exec(path);if(m)marks.add(`wave:traction:${m[1]}`);
 m=/^physics\.[^.]+\.prescribed_velocity\.([^.\[]+)/.exec(path);if(m)marks.add(`wave:velocity:${m[1]}`);
 if(/^physics\.[^.]+\.(prescribed_velocity|traction)$/.test(path))marks.add('wave');
 m=/^physics\.[^.]+\.(body_force_density|volume_fraction|filter_radius)/.exec(path);if(m)marks.add(`wave:${m[1]}`);
 m=/^physics\.[^.]+\.(penalization_exponent|minimum_stiffness_ratio|move_limit|relative_tolerance|iteration_limit)/.exec(path);if(m)marks.add('wave:optimizer');
 m=/^physics\.[^.]+\.(prescribed_temperature|inward_heat_flux|convection|prescribed_acoustic_pressure|outward_normal_velocity|specific_acoustic_impedance)\.([^.\[]+)/.exec(path);
 if(m)marks.add(`wave:bc:${m[1]}:${m[2]}`);
 m=/^physics\.[^.]+\.(frequency|ports|absorbing|pml|element_order|mode_count|flux_walls)/.exec(path);if(m)marks.add(`wave:${m[1]}`);
 if(/^physics\.[^.]+\.(supports|electric_potential|coils|conductors)$/.test(path))marks.add('wave');
 if(/^physics\.[^.]+$/.test(path))marks.add('wave');
 if(/^materials\./.test(path))marks.add('wave:material');
 return marks;
}
const CONDITION_LABEL={prescribed_temperature:W.fixed_temperature,inward_heat_flux:W.inward_heat_flux,convection:W.convection,
 prescribed_acoustic_pressure:W.prescribed_pressure,outward_normal_velocity:W.normal_velocity,specific_acoustic_impedance:W.impedance};
/** The tree rows of the kind: the kind, its keys, its conditions and its materials. */
export function waveRows(doc,check=null){
 const e=waveOf(doc);if(!e)return [];
 const marks=markedWaveRows(check,e.type),rows=[];
 const row=(key,label,level,note,problem=false,korean={})=>rows.push({key,label,level,note,problem:problem||marks.has(key),...korean});
 if(isMoistureKind(e.type))moistureRows(doc,e,row,usedMaterials(doc));
 else if(isCellKind(e.type))cellRows(doc,e,row);
 else if(isRotating(e.type))rotatingRows(doc,e,row);
 else if(e.type===DRIVEN){
  const ports=e.ports||[];
  row('wave',W.driven,2,ports.length?`${ports.length} port${ports.length===1?'':'s'} · ${W.other_faces_pec}`:W.no_port,!ports.length);
  row('wave:frequency',W.frequency,3,frequencyWords(e.frequency));
  row('wave:ports',W.ports,3,ports.join(', ')||W.no_port,!ports.length);
  if(e.absorbing?.length)row('wave:absorbing',W.absorbing,3,e.absorbing.join(', '));
  if(e.pml)row('wave:pml',W.matched_layer,3,matchedLayerText(e));
  row('wave:element_order',W.element_order,3,String(e.element_order??1));
  row('wave:material',W.permittivity,3,usedMaterials(doc).map(n=>`${n} ${permittivityWords(doc.materials?.[n]?.relative_permittivity)}`).join(' · '));
 }else if(e.type===INDUCTION){
  const coils=Object.entries(e.coils||{});
  row('wave',W.induction,2,coils.length?`${coils.length} coil${coils.length===1?'':'s'}`:W.no_coil,!coils.length);
  row('wave:frequency',W.frequency,3,frequencyWords(e.frequency));
  coils.forEach(([n,c])=>row(`wave:coil:${n}`,`${W.coil} ${n}`,3,`${c.turns} turn${c.turns===1?'':'s'} · ${c.current} · r ${c.inner_radius} to ${c.outer_radius}`));
  if(e.flux_walls?.length)row('wave:flux_walls',W.flux_walls,3,e.flux_walls.join(', '));
  for(const key of ['prescribed_temperature','inward_heat_flux'])
   for(const [b,v] of Object.entries(e[key]||{}))row(`wave:bc:${key}:${b}`,CONDITION_LABEL[key],3,`${b} · ${v}`);
  for(const [b,v] of Object.entries(e.convection||{}))row(`wave:bc:convection:${b}`,W.convection,3,`${b} · ${v.heat_transfer_coefficient}, ${v.ambient_temperature}`);
  row('wave:material',W.materials,3,'σ, μr, k');
 }else if(MAGNETIC.includes(e.type)){
  const coils=Object.entries(e.coils||{}),conductors=Object.entries(e.conductors||{}),ports=coils.length+conductors.length;
  row('wave',kindName(e.type),2,ports?`${ports} port${ports===1?'':'s'} · ${W.other_faces_natural}`:W.no_magnetic_port,!ports);
  if(e.type===EDDY)row('wave:frequency',W.frequency,3,frequencyWords(e.frequency));
  conductors.forEach(([n,c])=>row(`wave:conductor:${n}`,`${W.conductor} ${n}`,3,`${c.region} · ${(c.terminals||[]).join(' → ')} · ${c.current}`));
  coils.forEach(([n,c])=>row(`wave:coil:${n}`,`${W.coil} ${n}`,3,`${c.turns} turn${c.turns===1?'':'s'} · ${c.current} · r ${c.inner_radius} to ${c.outer_radius}`));
  if(e.flux_walls?.length)row('wave:flux_walls',W.flux_walls,3,e.flux_walls.join(', '));
  row('wave:material',W.materials,3,usedMaterials(doc).map(n=>`${n} ${magneticWords(doc.materials?.[n],e.type)}`).join(' · '));
 }else if(isFlowKind(e.type)){
  const velocities=Object.entries(e.prescribed_velocity||{});
  row('wave',kindName(e.type),2,velocities.length?W.other_faces_stress_free:W.no_velocity,!velocities.length);
  velocities.forEach(([b,v],k)=>row(`wave:velocity:${b}`,W.prescribed_velocity,3,`${b} · (${componentsOf(v).join(', ')})${k===0&&velocities.length>1?` · ${W.first_holds}`:''}`));
  for(const [b,v] of Object.entries(e.traction||{}))row(`wave:traction:${b}`,W.traction,3,`${b} · (${componentsOf(v).join(', ')})`);
  if(e.body_force_density)row('wave:body_force_density',W.body_force,3,`(${componentsOf(e.body_force_density).join(', ')})`);
  row('wave:material',W.materials,3,usedMaterials(doc).map(n=>`${n} η ${doc.materials?.[n]?.dynamic_viscosity??'—'}${e.type===NAVIER_STOKES3D?`, ρ ${doc.materials?.[n]?.mass_density??'—'}`:''}`).join(' · '));
 }else if(e.type===TOPOLOGY){
  const supports=Object.keys(e.supports||{}),loads=Object.keys(e.traction||{}).length+(e.body_force_density?1:0);
  row('wave',W.topology,2,!supports.length?W.no_support:!loads?W.no_load:`f ${e.volume_fraction??'—'} · ${W.other_faces_traction_free}`,!supports.length||!loads);
  for(const [b,v] of Object.entries(e.supports||{}))row(`wave:support:${b}`,W.support,3,`${b} · ${W[v]??v}`);
  for(const [b,v] of Object.entries(e.traction||{}))row(`wave:traction:${b}`,W.traction,3,`${b} · (${componentsOf(v).join(', ')})`);
  if(e.body_force_density)row('wave:body_force_density',W.body_force,3,`(${componentsOf(e.body_force_density).join(', ')})`);
  row('wave:volume_fraction',W.volume_fraction,3,String(e.volume_fraction??'—'),e.volume_fraction===undefined);
  row('wave:filter_radius',W.filter_radius,3,String(e.filter_radius??'—'),e.filter_radius===undefined);
  row('wave:optimizer',W.optimizer,3,`p ${e.penalization_exponent??3} · ${W.iteration_limit.toLowerCase()} ${e.iteration_limit??200}`);
  row('wave:material',W.materials,3,W.solid_kept);
 }else if(e.type===MOVING){   // shown as the file writes it; the page edits none of its keys
  const walls=Array.isArray(e.flux_walls)?e.flux_walls:[];
  row('wave',W.moving,2,W.other_faces_natural);
  for(const [n,m] of Object.entries(isObject(e.motion)?e.motion:{})){
   const t=isObject(m.translation)?m.translation:null,r=isObject(m.rotation)?m.rotation:null;
   const how=t?`${W.translation} (${componentsOf(t.velocity).join(', ')})`:r?`${W.rotation} ${r.angular_velocity??''} · (${componentsOf(r.axis_direction).join(', ')})`:'—';
   row(`wave:motion:${n}`,W.motion_body,3,`${n} · ${m.region??''} · ${how}`);
  }
  for(const [c,v] of Object.entries(isObject(e.coils)?e.coils:{}))row(`wave:coil:${c}`,W.coil,3,`${c} · ${v.current??''} · ${v.turns??''}`);
  const applied=componentsOf(e.applied_flux_density);if(applied.length)row('wave:applied',W.applied_field,3,`(${applied.join(', ')})`);
  if(walls.length||applied.length)row('wave:flux_walls',W.flux_walls,3,walls.length?walls.join(', '):'—');   // only an applied field needs them
 }else if(e.type===CONJUGATE){   // C1
  const f=isObject(e.flow)?e.flow:{},inlets=Object.keys(f.prescribed_velocity||{}),fixed=Object.keys(e.prescribed_temperature||{});
  const model=/(^|\.)stokes(2d|3d)?$/.test(f.model??'')?W.stokes:W.navier_stokes;
  row('wave',W.conjugate,2,inlets.length?`${model} · ${W.other_faces_insulated}`:W.no_inlet,!inlets.length);
  for(const [b,v] of Object.entries(f.prescribed_velocity||{}))row(`wave:velocity:${b}`,W.conjugate_velocity,3,`${b} · ${typeof v==='string'?v:`(${componentsOf(v).join(', ')})`}`);
  for(const [b,v] of Object.entries(f.traction||{}))row(`wave:traction:${b}`,W.traction,3,`${b} · ${typeof v==='string'?v:`(${componentsOf(v).join(', ')})`}`);
  for(const key of ['prescribed_temperature','inward_heat_flux'])
   for(const [b,v] of Object.entries(e[key]||{}))row(`wave:bc:${key}:${b}`,CONDITION_LABEL[key],3,`${b} · ${v}`);
  for(const [b,v] of Object.entries(e.convection||{}))row(`wave:bc:convection:${b}`,W.convection,3,`${b} · ${v.heat_transfer_coefficient}, ${v.ambient_temperature}`);
  for(const [r,v] of Object.entries(e.heat_source_density||{}))row(`wave:source:${r}`,W.heat_source,3,`${r} · ${v}`);
  row('wave:element_order',W.element_order,3,`${e.element_order??2} · ${W[e.stabilization??'supg']??e.stabilization}`);
  row('wave:material',W.materials,3,fixed.length?'k, ρc, η, ρ':W.no_fixed_temperature,!fixed.length);
 }else if(PIEZO.includes(e.type)){
  const modes=e.type===PIEZO_MODES,el=electrodesOf(e),drive=modes?el.ground.length&&el.terminal.length:el.driven.length;
  row('wave',kindName(e.type),2,drive?W.other_faces_free:modes?W.no_electrode:W.no_potential,!drive);
  if(modes)row('wave:mode_count',W.mode_count,3,String(e.mode_count??''));
  else row('wave:frequency',W.frequencies,3,frequencyWords(e.frequency));
  row('wave:element_order',W.element_order,3,String(e.element_order??1));
  for(const [b,v] of Object.entries(e.supports||{}))row(`wave:support:${b}`,W.support,3,`${b} · ${W[v]??v}`);
  if(modes){
   row('wave:ground_electrodes',W.ground_electrodes,3,el.ground.join(', ')||'—',!el.ground.length);
   row('wave:terminal_electrode',W.terminal_electrode,3,el.terminal.join(', ')||'—',!el.terminal.length);
  }else for(const [b,v] of Object.entries(e.electric_potential||{}))row(`wave:potential:${b}`,W.electric_potential,3,`${b} · ${v}`);
  if(el.floating.length)row('wave:floating_electrodes',W.floating_electrodes,3,el.floating.join(', '));
  row('wave:material',W.materials,3,`ρ, ${W.tensors}`);
 }else{
  const modes=e.type===AMODES,drive=Object.keys(e.outward_normal_velocity||{}).length+Object.keys(e.prescribed_acoustic_pressure||{}).length;
  row('wave',modes?W.modes:W.pressure,2,modes?`${e.mode_count??''} mode${e.mode_count===1?'':'s'} · ${W.other_faces_rigid}`:drive?W.other_faces_rigid:W.no_drive,!modes&&!drive);
  if(modes)row('wave:mode_count',W.mode_count,3,String(e.mode_count??''));
  else row('wave:frequency',W.frequencies,3,frequencyWords(e.frequency));
  for(const key of ['prescribed_acoustic_pressure','outward_normal_velocity','specific_acoustic_impedance'])
   for(const [b,v] of Object.entries(e[key]||{}))row(`wave:bc:${key}:${b}`,CONDITION_LABEL[key],3,`${b} · ${v}`);
  for(const [r,d] of Object.entries(e.narrow_ducts||{}))   // R12
   row(`wave:narrow:${r}`,W.narrow_duct,3,`${r} · ${W[d.cross_section]??d.cross_section} ${d.radius??d.gap} · ${d.ambient_temperature}`);
  row('wave:material',W.materials,3,e.narrow_ducts?'c, ρ, η, κ, c_p':'c, ρ');
 }
 return rows;
}
const permittivityWords=v=>v===undefined?'1':isObject(v)?`${v.re} + ${v.im}i`:String(v);
/** A magnetic material in words: μr, B_r, the B-H curve (magnetostatics) or σ, μr (eddy currents). */
function magneticWords(m,type){
 m=isObject(m)?m:{};
 if(type===EDDY)return `σ ${m.electrical_conductivity??'0 S/m'}, μr ${m.relative_permeability??1}`;
 if(isObject(m.bh_model))return m.bh_model.type==='frohlich'?`B-H μi ${m.bh_model.initial_relative_permeability}, B_s ${m.bh_model.saturation_flux_density}`:'B-H table';
 return `μr ${m.relative_permeability??1}${Array.isArray(m.remanent_flux_density)?`, B_r (${m.remanent_flux_density.join(', ')})`:''}`;
}
/** The run row's words of a record. */
export const runWords=r=>isMoistureRecord(r)?moistureRunWords(r):isCellRecord(r)?cellRunWords(r):isRotatingRecord(r)?rotatingRunWords():({[DRIVEN_RECORD]:W.run_driven,[INDUCTION_RECORD]:W.run_induction,[PRESSURE_RECORD]:W.run_pressure,
 [AMODES_RECORD]:W.run_modes,[MAGNETOSTATICS_RECORD]:W.run_magnetostatics,[EDDY_RECORD]:W.run_eddy,[PIEZO_MODES_RECORD]:W.run_piezo_modes,
 [PIEZO_HARMONIC_RECORD]:W.run_piezo_harmonic,[TOPOLOGY_RECORD]:W.run_topology,[CONJUGATE_RECORD]:W.run_conjugate,
  [STOKES3D_RECORD]:W.run_flow,[NAVIER_STOKES3D_RECORD]:W.run_flow,[MOVING_RECORD]:W.run_moving})[r?.result]??'';

// ---- results -------------------------------------------------------------------------------------

const q=(field,label,unit,where)=>Object.freeze({field,label,unit,title:label,where});
const FLOW_QUANTITIES=Object.freeze([q('speed',W.speed,'m/s','nodes'),q('velocity_x',W.velocity_x,'m/s','nodes'),
 q('velocity_y',W.velocity_y,'m/s','nodes'),q('velocity_z',W.velocity_z,'m/s','nodes'),q('pressure',W.flow_pressure,'Pa','nodes')]);
/** The quantities of each record, the default first. */
export const QUANTITIES=Object.freeze({
 [DRIVEN_RECORD]:Object.freeze([q('electric_field_magnitude',W.electric_field,'V/m','triangles'),
  q('electric_field_phase_x',W.phase_x,'degrees','triangles'),q('electric_field_phase_y',W.phase_y,'degrees','triangles'),
  q('electric_field_phase_z',W.phase_z,'degrees','triangles')]),
 [INDUCTION_RECORD]:Object.freeze([q('temperature',W.temperature,'K','nodes'),q('magnetic_flux_density_magnitude',W.flux_density,'T','triangles'),
  q('loss_density',W.loss_density,'W/m³','triangles'),q('heat_flux_magnitude',W.heat_flux,'W/m²','triangles')]),
 [PRESSURE_RECORD]:Object.freeze([q('acoustic_pressure_magnitude',W.pressure_magnitude,'Pa','nodes'),
  q('acoustic_pressure_phase',W.pressure_phase,'degrees','nodes'),q('sound_pressure_level',W.spl,'dB','nodes')]),
 [AMODES_RECORD]:Object.freeze([q('acoustic_pressure',W.mode_shape,'Pa','nodes')]),
 [MAGNETOSTATICS_RECORD]:Object.freeze([q('magnetic_flux_density_magnitude',W.flux_density,'T','triangles'),
  q('magnetic_flux_density_x',W.flux_density_x,'T','triangles'),q('magnetic_flux_density_y',W.flux_density_y,'T','triangles'),
  q('magnetic_flux_density_z',W.flux_density_z,'T','triangles'),q('magnetic_field_magnitude',W.magnetic_field,'A/m','triangles'),
  q('relative_permeability',W.permeability,'1','triangles'),q('current_density_magnitude',W.current_density,'A/m²','triangles')]),
 [EDDY_RECORD]:Object.freeze([q('magnetic_flux_density_magnitude',W.flux_density,'T','triangles'),
  q('current_density_magnitude',W.current_density,'A/m²','triangles'),q('joule_power_density',W.joule_density,'W/m³','triangles')]),
 [PIEZO_MODES_RECORD]:Object.freeze([q('mode_shape_magnitude',W.piezo_shape,'relative','nodes'),q('mode_shape_x',W.piezo_shape_x,'relative','nodes'),
  q('mode_shape_y',W.piezo_shape_y,'relative','nodes'),q('mode_shape_z',W.piezo_shape_z,'relative','nodes')]),
 [PIEZO_HARMONIC_RECORD]:Object.freeze([q('displacement_magnitude',W.displacement,'m','nodes'),
  q('electric_potential_magnitude',W.potential_magnitude,'V','nodes'),q('electric_potential_phase',W.potential_phase,'degrees','nodes')]),
 [TOPOLOGY_RECORD]:Object.freeze([q('filtered_density',W.filtered_density,'1','triangles'),q('design_density',W.design_density,'1','triangles'),
  q('displacement_magnitude',W.displacement_final,'m','nodes')]),
 [CONJUGATE_RECORD]:Object.freeze([q('temperature',W.temperature,'K','nodes'),q('velocity_magnitude',W.flow_speed,'m/s','nodes')]),
 [STOKES3D_RECORD]:FLOW_QUANTITIES,[NAVIER_STOKES3D_RECORD]:FLOW_QUANTITIES,
 [MOVING_RECORD]:Object.freeze([q('magnetic_flux_density_magnitude',W.flux_density,'T','triangles'),
  q('current_density_magnitude',W.current_density,'A/m²','triangles'),q('joule_power_density',W.joule_density,'W/m³','triangles'),
  q('speed',W.conductor_speed,'m/s','triangles'),q('magnetic_peclet_number',W.magnetic_peclet,'1','triangles')]),...MOISTURE_QUANTITIES,...CELL_QUANTITIES,[ROTATING_RECORD]:ROTATING_QUANTITIES});
export const quantitiesOf=r=>QUANTITIES[r?.result]??[];
export const quantityOf=(r,field)=>quantitiesOf(r).find(x=>x.field===field)??quantitiesOf(r)[0]??null;

function decode(b64,Type){
 const bin=atob(b64),bytes=new Uint8Array(bin.length);for(let k=0;k<bin.length;k++)bytes[k]=bin.charCodeAt(k);
 return new Type(bytes.buffer,bytes.byteOffset,bytes.byteLength/Type.BYTES_PER_ELEMENT);
}
function encode(a){
 const bytes=new Uint8Array(a.buffer,a.byteOffset,a.byteLength);let s='';
 for(let k=0;k<bytes.length;k+=0x8000)s+=String.fromCharCode(...bytes.subarray(k,k+0x8000));
 return btoa(s);
}
/** The finite range of values: {lo, hi}, or null when no value is finite. */
const range=values=>{let lo=Infinity,hi=-Infinity;for(const v of values){if(!Number.isFinite(v))continue;if(v<lo)lo=v;if(v>hi)hi=v;}return lo<=hi?{lo,hi}:null;};

/** The menu of a record: [{index, label}] (ports, frequencies or modes; none for induction heating and the magnetic
 * kinds). */
export function menuOf(r){
 if(isMoistureRecord(r))return moistureMenu(r);
 if(isCellRecord(r))return cellMenu(r);
 if(isRotatingRecord(r))return rotatingMenu(r);
 if(r?.result===DRIVEN_RECORD)return (r.values.ports||[]).map((p,k)=>({index:k+1,label:`${W.port} ${k+1} · ${p}`}));
 if(r?.result===PIEZO_MODES_RECORD)return (r.values.modes||[]).map(m=>({index:m.index,label:`${W.mode} ${m.index} · f_r ${frequencyText(m.resonant_frequency.value)}`}));
 if(r?.result===PRESSURE_RECORD||r?.result===PIEZO_HARMONIC_RECORD)return (r.values.frequencies||[]).map(f=>({index:f.index,label:`${W.frequency} ${f.index} · ${frequencyText(f.frequency.value)}`}));
 if(r?.result===AMODES_RECORD)return (r.values.frequencies||[]).map(f=>({index:f.mode,label:`${W.mode} ${f.mode} · ${frequencyText(f.frequency.value)}`}));
 return [];
}
export const menuWord=r=>isMoistureRecord(r)?TIME_WORD:isCellRecord(r)?CASE_WORD:isRotatingRecord(r)?MODE_WORD:({[DRIVEN_RECORD]:W.port,[PRESSURE_RECORD]:W.frequency,[AMODES_RECORD]:W.mode,[PIEZO_MODES_RECORD]:W.mode,
 [PIEZO_HARMONIC_RECORD]:W.frequency})[r?.result]??null;
/** The words of a menu index outside 1..N, as the run route says them. */
export const menuRefusal=(r,n)=>`${({[DRIVEN_RECORD]:'port',[PRESSURE_RECORD]:'frequency',[AMODES_RECORD]:'mode',[PIEZO_MODES_RECORD]:'mode',
 [PIEZO_HARMONIC_RECORD]:'frequency'})[r.result]}: 1 to ${n}`;
function entryRow(r,packed,per,entry,k){
 const n=menuOf(r).length;
 if(!Number.isInteger(entry)||entry<1||entry>n)fail(menuRefusal(r,n));
 const all=decode(r.surface[packed],Float32Array),size=all.length/n/per;
 return all.subarray(((entry-1)*per+k)*size,((entry-1)*per+k+1)*size);
}
/** One field's values at the surface from the record: per surface node or per surface triangle. */
export function recordValues(r,field,entry=1){
 if(isMoistureRecord(r))return moistureValues(r,field,entry);
 if(isCellRecord(r))return cellValues(r,field,entry);
 const s=r.surface;
 if(r.result===DRIVEN_RECORD){
  if(typeof s.port_fields!=='string')return null;
  const k=QUANTITIES[DRIVEN_RECORD].findIndex(x=>x.field===field);
  return entryRow(r,'port_fields',4,entry,k);
 }
 if(r.result===PRESSURE_RECORD){
  const k=QUANTITIES[PRESSURE_RECORD].findIndex(x=>x.field===field);
  return entryRow(r,'frequency_fields',3,entry,k);
 }
 if(r.result===AMODES_RECORD)return entryRow(r,'mode_pressures',1,entry,0);
 if(r.result===PIEZO_HARMONIC_RECORD){
  const k=QUANTITIES[PIEZO_HARMONIC_RECORD].findIndex(x=>x.field===field);
  return entryRow(r,'frequency_fields',3,entry,k);
 }
 if(r.result===PIEZO_MODES_RECORD){
  const n=menuOf(r).length;if(!Number.isInteger(entry)||entry<1||entry>n)fail(menuRefusal(r,n));
  const all=decode(s.mode_shapes,Float32Array),per=all.length/n,phi=all.subarray((entry-1)*per,entry*per),out=new Float32Array(per/3);
  const c={mode_shape_x:0,mode_shape_y:1,mode_shape_z:2}[field];
  for(let i=0;i<out.length;i++)out[i]=c===undefined?Math.hypot(phi[3*i],phi[3*i+1],phi[3*i+2]):phi[3*i+c];
  return out;
 }
 if(field==='temperature')return decode(s.temperature,Float32Array);
 return typeof s[field]==='string'?decode(s[field],Float32Array):null;
}
/** The surface the result view loads for a quantity and a menu entry: values per vertex (a triangle field gets
 * its own three vertices per triangle), the finite range as the colour range; null when the record has no such
 * field (a driven run that saved no fields). */
export function waveSurface(r,field,entry=1,phase=0){
 const s=r.surface,quantity=quantityOf(r,field);if(!quantity)return null;
 if(isRotatingRecord(r))return rotatingSurface(r,quantity.field,entry,phase);
 if(r.result===PIEZO_MODES_RECORD){   // drawn deformed, as a natural frequency (its words and scale)
  if(typeof s?.mode_shapes!=='string')return null;
  const n=menuOf(r).length;if(!Number.isInteger(entry)||entry<1||entry>n)fail(menuRefusal(r,n));
  const out=modesSurface(r,entry,quantity.field);
  return {...out,temperature_min:{...out.temperature_min,unit:quantity.unit},temperature_max:{...out.temperature_max,unit:quantity.unit},entry};
 }
 const values=recordValues(r,quantity.field,entry);if(!values)return null;
 const span=range(values)??{lo:0,hi:0};
 const base={...s,temperature_min:{value:span.lo,unit:quantity.unit},temperature_max:{value:span.hi,unit:quantity.unit},field:quantity.field,entry};
 for(const k of ['port_fields','frequency_fields','mode_pressures','port_field_names','frequency_field_names','values','minimum','maximum',
  'magnetic_flux_density_magnitude','loss_density','heat_flux_magnitude',...quantitiesOf(r).map(x=>x.field),...PACKED,...CELL_PACKED,...PACKED_ROTATING])delete base[k];
 if(quantity.where==='triangles')return {...base,...perTriangle(s,values)};
 return {...base,temperature:encode(Float32Array.from(values))};
}
/** A cut answer of a quantity as the view's cut (a triangle field expanded per triangle; the finite range). */
export function waveCut(answer,r){
 if(!answer.field||answer.field==='temperature')return answer;
 const values=decode(answer.values,Float32Array),span=range(values)??{lo:0,hi:0},unit=quantityOf(r,answer.field)?.unit??'';
 const out={...answer,temperature_min:{value:span.lo,unit},temperature_max:{value:span.hi,unit}};
 if(answer.location!=='triangles')return {...out,temperature:answer.values};
 const ex=perTriangle({positions:answer.positions,indices:answer.indices,counts:answer.counts},values);
 return {...out,positions:ex.positions,indices:ex.indices,temperature:ex.temperature};
}
/** A frequency for people: Hz, kHz, MHz or GHz, six significant figures. */
export function frequencyText(hz){
 const a=Math.abs(hz),[k,u]=a>=1e9?[1e9,'GHz']:a>=1e6?[1e6,'MHz']:a>=1e3?[1e3,'kHz']:[1,'Hz'];
 return `${sig(hz/k)} ${u}`;
}
const dB=m=>m>0?`${sig(20*Math.log10(m),4)} dB`:'—';
/** The S matrix as rows: [S[q, d], |S|, dB, phase]. */
export function scatteringRows(values){
 return (values.scattering_parameter||[]).map(s=>[`S[${s.port_out}, ${s.port_in}]`,`${sig(s.magnitude,6)}`,s.magnitude_db===null?'—':`${sig(s.magnitude_db,4)} dB`,`${sig(s.phase_degrees,5)}°`]);
}
/** |z| and its phase in degrees of {re, im}. */
const polar=z=>({magnitude:Math.hypot(z.re,z.im),phase_degrees:Math.atan2(z.im,z.re)*180/Math.PI});
/** A complex value in words: re ± im i unit (|z|, phase°). */
const complexText=(z,unit)=>`${sig(z.re)} ${z.im<0?'−':'+'} ${sig(Math.abs(z.im))}i ${unit} (|·| ${sig(z.magnitude)} ${unit}, ${sig(z.phase_degrees,5)}°)`;
/** A port matrix {values, unit} as rows [label[row, column], value]; none when it is null (a nonlinear document). */
const matrixRows=(m,ports,label,unit)=>!m||!Array.isArray(m.values)?[]:m.values.flatMap((row,i)=>row.map((v,j)=>
 [`${label}[${ports?.[i]?.port??i+1}, ${ports?.[j]?.port??j+1}]`,`${sig(v)} ${unit}`]));
/** A moving-conductor record's values: per body its force, torque and loss (with the Lorentz note), the conductor
 * loss, the engine's motion block and every warning as its code and the engine's text. */
export function movingValueRows(values){
 const v=x=>x&&typeof x.value==='number'?`${sig(x.value)} ${x.unit??''}`.trim():'—';
 const vec=x=>x&&Array.isArray(x.values)?`(${x.values.map(c=>sig(c)).join(', ')}) ${x.unit??''}`.trim():'—';
 const m=isObject(values.motion)?values.motion:{};
 return [...Object.entries(isObject(values.motions)?values.motions:{}).flatMap(([n,b])=>[
   [`${W.motion_body} ${n}: ${W.lorentz_force}`,`${vec(b.lorentz_force)} · ${b.lorentz_note??''}`],
   [`${W.motion_body} ${n}: ${W.lorentz_torque}`,vec(b.lorentz_torque)],[`${W.motion_body} ${n}: ${W.body_loss}`,v(b.loss)],
   ...(b.scope_note?[[`${W.motion_body} ${n}: ${W.scope}`,String(b.scope_note)]]:[])]),
  [W.conductor_loss,v(values.conductor_loss)],[W.formulation,String(m.formulation??'—')],
  [W.peclet_max,typeof m.peclet_max==='number'?String(sig(m.peclet_max,4)):'—'],
  [W.skin_cells,typeof m.skin_cells==='number'?String(sig(m.skin_cells,4)):'—'],
  [W.flux_wall_exits,String(m.flux_wall_exits??'—')],[W.wall_image,typeof m.wall_image==='number'?String(sig(m.wall_image,4)):'—'],
  [W.edges,String(values.mesh?.edges??'—')],
  ...(values.warnings||[]).map(w=>[W.warning,typeof w==='string'?w:`${w.code??''} ${w.message??''}`.trim()+(w.acknowledged?` (${W.acknowledged}: ${w.acknowledged})`:'')])];
}
/** The values table of a record: [label, value] rows. */
export function waveValueRows(values,result){
 if(result===MOVING_RECORD)return movingValueRows(values);
 if(result===CONJUGATE_RECORD){   // C1
  const v=x=>x&&typeof x.value==='number'?`${sig(x.value)} ${x.unit??''}`.trim():'—';
  return [...Object.entries(values.temperature_by_region||{}).flatMap(([r,t])=>[[`${W.region} ${r}: ${W.tmax}`,v(t.maximum)],
    [`${W.region} ${r}: ${W.tmean}`,v(t.mean)]]),
   ...Object.entries(values.mixing_cup_temperature||{}).map(([b,t])=>[`${W.mixing_cup} ${b}`,v(t)]),
   ...Object.entries(values.solid_to_fluid_heat_rate||{}).map(([r,q])=>[`${W.solid_to_fluid} ${r}`,v(q)]),
   [W.pressure_drop,v(values.pressure_drop)],[W.energy_balance,Number(values.relative_energy_balance).toExponential(2)],
   [W.cell_peclet,String(sig(values.maximum_cell_peclet_number,4))],
   ...(values.warnings||[]).map(w=>[W.warning,typeof w==='string'?w:`${w.code??''} ${w.message??''}`.trim()])];
 }
 if(isMoistureRecord({result}))return moistureValueRows(values);
 if(isCellRecord({result}))return cellValueRows(values);
 if(isRotatingRecord({result}))return rotatingValueRows(values);
 if(result===DRIVEN_RECORD)return [[W.frequency,frequencyText(values.frequency.value)],[W.element_order,String(values.element_order)],
  [W.ports,(values.ports||[]).join(', ')],
  ...(values.lost_power_fraction||[]).map(l=>[`${W.lost_power}, ${W.port.toLowerCase()} ${l.port}`,String(sig(l.value,6))]),
  ...(typeof values.layer_return==='number'?[[W.layer_return,String(sig(values.layer_return,2))]]:[]),
  [W.reciprocity,Number(values.reciprocity_residual).toExponential(2)]];
 if(result===INDUCTION_RECORD)return [[W.frequency,frequencyText(values.frequency.value)],[W.induced_power,`${sig(values.induced_power.value)} W`],
  [W.generated_heat,`${sig(values.generated_heat_rate.value)} W`],[W.outward_heat,`${sig(values.outward_heat_rate.value)} W`],
  ...(values.coils||[]).flatMap(c=>[[`${W.coil} ${c.coil}: ${W.resistance}`,`${sig(c.resistance.value)} Ω`],
   [`${W.coil} ${c.coil}: ${W.inductance}`,`${sig(c.inductance.value)} H`],[`${W.coil} ${c.coil}: ${W.reactance}`,`${sig(c.reactance.value)} Ω`]]),
  ...Object.entries(values.regions||{}).filter(([,p])=>p.value>0).map(([n,p])=>[`${W.region_power} ${n}`,`${sig(p.value)} W`]),
  ...Object.entries(values.heat_rate_by_boundary||{}).map(([n,p])=>[`${W.heat_rate} ${n}`,`${sig(p.value)} W`]),
  [W.tmin,`${sig(values.temperature_min.value)} K`],[W.tmax,`${sig(values.temperature_max.value)} K`]];
 if(result===PRESSURE_RECORD)return [...(values.frequencies||[]).map(f=>[`${W.largest_p} at ${frequencyText(f.frequency.value)}`,
  `${sig(f.maximum_acoustic_pressure_amplitude.value)} Pa (${f.maximum_sound_pressure_level?`${sig(f.maximum_sound_pressure_level.value,4)} dB`:'—'})`]),
  ...Object.entries(values.narrow_ducts||{}).flatMap(([r,d])=>(d.effective_fluid||[]).flatMap(x=>[   // R12
   [`${W.effective_density}, ${r} at ${frequencyText(x.frequency.value)}`,complexText({...x.mass_density,...polar(x.mass_density)},'kg/m³')],
   [`${W.effective_bulk_modulus}, ${r} at ${frequencyText(x.frequency.value)}`,complexText({...x.bulk_modulus,...polar(x.bulk_modulus)},'Pa')]]))];
 if(result===TOPOLOGY_RECORD)return [[W.initial_compliance,`${sig(values.initial_compliance.value)} J`],[W.compliance,`${sig(values.compliance.value)} J`],
  [W.updates,`${values.iterations} (${W.stopped.toLowerCase()}: ${values.reason})`],[W.final_volume,String(sig(values.final_volume_fraction,6))],
  [W.last_update,values.last_relative_update===null?'—':String(sig(values.last_relative_update,4))],[W.largest_u,`${sig(values.maximum_displacement.value)} m`]];
 if(result===AMODES_RECORD)return (values.frequencies||[]).map(f=>[`${W.natural_frequency} ${f.mode}`,frequencyText(f.frequency.value)]);
 if(FLOW_RECORDS.includes(result))return flowValueRows(values);
 if(result===MAGNETOSTATICS_RECORD)return [
  ...(values.ports||[]).map(p=>[`${W.flux_linkage}, ${p.port} (${p.current.value} A)`,`${sig(p.flux_linkage.value)} Wb`]),
  [W.magnetic_energy,`${sig(values.magnetic_energy.value)} J`],
  ...(values.magnetic_coenergy?[[W.coenergy,`${sig(values.magnetic_coenergy.value)} J`]]:[]),
  ...matrixRows(values.inductance_matrix,values.ports,W.inductance_matrix,'H'),
  ...(values.newton?[[W.newton,String(values.newton.iterations)],[W.newton_residual,Number(values.newton.relative_residual).toExponential(2)]]:[])];
 if(result===EDDY_RECORD)return [[W.frequency,frequencyText(values.frequency.value)],
  ...(values.impedance_matrix||[]).flat().map(z=>[`${W.impedance_z}[${z.port_row}, ${z.port_column}]`,complexText(z,'Ω')]),
  ...matrixRows(values.resistance_matrix,values.ports,W.resistance_matrix,'Ω'),...matrixRows(values.inductance_matrix,values.ports,W.inductance_matrix,'H'),
  [W.induced_power,`${sig(values.induced_power.value)} W`],
  ...Object.entries(values.region_power||{}).filter(([,p])=>p.value>0).map(([n,p])=>[`${W.region_power} ${n}`,`${sig(p.value)} W`])];
 if(result===PIEZO_MODES_RECORD)return (values.modes||[]).flatMap(m=>[
  [`${W.mode} ${m.index}: ${W.resonant}`,frequencyText(m.resonant_frequency.value)],
  [`${W.mode} ${m.index}: ${W.antiresonant}`,frequencyText(m.antiresonant_frequency.value)],
  [`${W.mode} ${m.index}: ${W.coupling}`,m.electromechanical_coupling_factor?String(sig(m.electromechanical_coupling_factor.value**2,6)):'—'],
  [`${W.mode} ${m.index}: ${W.pairing}`,m.reason&&m.reason.startsWith(m.pairing)?m.reason:`${m.pairing}${m.reason?` (${m.reason})`:''}`],
  [`${W.mode} ${m.index}: ${W.mac}`,String(sig(m.modal_assurance_criterion,6))],
  [`${W.mode} ${m.index}: ${W.residual}`,Number((values.frequencies||[])[m.index-1]?.relative_residual).toExponential(2)]]);
 if(result===PIEZO_HARMONIC_RECORD)return [[W.driven_electrode,values.driven_electrode??W.no_admittance],
  ...(values.frequencies||[]).flatMap(f=>[[`${W.largest_u} at ${frequencyText(f.frequency.value)}`,`${sig(f.maximum_displacement_amplitude.value)} m`],
   ...(f.admittance?[[`${W.admittance} at ${frequencyText(f.frequency.value)}`,complexText(f.admittance,'S')],
    [`${W.impedance_z} at ${frequencyText(f.frequency.value)}`,f.impedance?complexText(f.impedance,'Ω'):'—']]:[])])];
 return [];
}
const vectorText=(v,unit)=>`(${v.map(x=>sig(x,4)).join(', ')}) ${unit}`;
/** The values of a 3D flow run: per boundary its outward flow rate and the force on the fluid through it; the mass
 * balance; for Stokes the force balance with the body force (both with the run's words: the forces are approximate
 * at a given mesh); the pressure range and gauge, the dissipation, the corner split and the Newton history. */
function flowValueRows(values){
 const b=values.balance,eq=values.equilibrium;
 return [...(values.boundaries||[]).flatMap(x=>[[`${W.flow_rate}, ${x.name}`,`${sig(x.flow_rate.value)} m³/s`],
   [`${W.force_on_fluid}, ${x.name}`,vectorText(x.force.value,'N')]]),
  [W.mass_balance,b.ratio===null?`${sig(b.sum.value)} m³/s`:`${sig(b.sum.value)} m³/s (${Number(b.ratio).toExponential(2)} of the largest inflow)`],
  ...(eq?[[W.force_balance,`${vectorText(eq.sum,'N')}${eq.ratio===null?'':` (${Number(eq.ratio).toExponential(2)} of the largest force)`}`]]:[]),
  ...(values.force_note?[[W.about_forces,values.force_note]]:[]),
  [W.pressure_range,`${sig(values.minimum_pressure.value)} to ${sig(values.maximum_pressure.value)} Pa`],
  ...(values.pressure_gauge?[[W.pressure_gauge,values.pressure_gauge]]:[]),
  [W.dissipation,`${sig(values.viscous_dissipation.value)} W`],[W.split_tetrahedra,String(values.split_corner_tetrahedra)],
  ...(values.newton_residuals?[[W.newton_steps,String(values.iteration_count)],
   [W.last_residual,Number(values.newton_residuals.at(-1)).toExponential(2)]]:[])];
}
/** The probe's line of a run of one of these kinds. */
export function waveProbeText(answer,unitShown){
 const at=`at (${answer.point.map(x=>sig(x,4)).join(', ')}) ${unitShown}, in ${answer.region}.`;
 if(answer.time_index!==undefined)return moistureProbeText(answer,at);
 if(answer.case_index!==undefined)return cellProbeText(answer,at);
 if(answer.static_displacement)return rotatingProbeText(answer,at);
 if(answer.electric_field_magnitude)return `${W.port} ${answer.port_index} (${answer.port}): |E| = ${sig(answer.electric_field_magnitude.value,4)} V/m, `+
  `phases ${answer.electric_field_phase.value.map(v=>v===null?'—':`${sig(v,4)}°`).join(', ')} ${at}`;
 if(answer.velocity&&answer.speed)return `u = ${vectorText(answer.velocity.value,'m/s')}, |u| = ${sig(answer.speed.value,4)} m/s, p = ${sig(answer.pressure.value,4)} Pa ${at}`;
 if(answer.velocity_magnitude&&answer.temperature)return `T = ${sig(answer.temperature.value)} K, |u| = ${sig(answer.velocity_magnitude.value,4)} m/s ${at}`;   // thermal.conjugate3d
 if(answer.fields_saved===false)return `${W.port} ${answer.port_index} (${answer.port}): ${W.no_fields} ${at}`;
 if(answer.filtered_density)return `ρ = ${sig(answer.filtered_density.value,4)}, x = ${sig(answer.design_density.value,4)}, |u| = ${sig(answer.displacement_magnitude.value,4)} m ${at}`;   // R12
 if(answer.displacement_magnitude){const p=answer.electric_potential;
  return `${frequencyText(answer.frequency.value)}: |u| = ${sig(answer.displacement_magnitude.value,4)} m, φ = ${sig(p.re,4)}${p.im<0?'−':'+'}${sig(Math.abs(p.im),4)}i V ${at}`;}
 if(answer.mode_shape_magnitude)return `${W.mode} ${answer.mode} (f_r ${frequencyText(answer.frequency.value)}): |u| = ${sig(answer.mode_shape_magnitude.value,4)} (relative) ${at}`;
 if(answer.magnetic_peclet_number)return `|B| = ${sig(answer.magnetic_flux_density_magnitude.value,4)} T, `+   // em.moving_conductor3d
  `|J| = ${sig(answer.current_density_magnitude.value,4)} A/m², J × B = ${vectorText(answer.lorentz_force_density.value,'N/m³')} `+
  `(|J × B| = ${sig(answer.lorentz_force_density_magnitude.value,4)} N/m³), ${W.joule_density.toLowerCase()} `+
  `${sig(answer.joule_power_density.value,4)} W/m³, |v| = ${sig(answer.speed.value,4)} m/s, `+
  `${W.magnetic_peclet.toLowerCase()} ${sig(answer.magnetic_peclet_number.value,4)} ${at}`;
 if(answer.joule_power_density)return `|B| = ${sig(answer.magnetic_flux_density_magnitude.value,4)} T, |J| = ${sig(answer.current_density_magnitude.value,4)} A/m², `+
  `${W.joule_density.toLowerCase()} ${sig(answer.joule_power_density.value,4)} W/m³ ${at}`;
 if(answer.magnetic_field_magnitude)return `B = (${answer.magnetic_flux_density.value.map(v=>sig(v,4)).join(', ')}) T, |B| = ${sig(answer.magnetic_flux_density_magnitude.value,4)} T, `+
  `|H| = ${sig(answer.magnetic_field_magnitude.value,4)} A/m, μr = ${sig(answer.relative_permeability.value,4)} ${at}`;
 if(answer.magnetic_flux_density_magnitude)return `T = ${sig(answer.temperature.value)} K, |B| = ${sig(answer.magnetic_flux_density_magnitude.value,4)} T, `+
  `${W.loss_density.toLowerCase()} ${sig(answer.loss_density.value,4)} W/m³ ${at}`;
 if(answer.frequency_index!==undefined){const p=answer.acoustic_pressure;
  return `${frequencyText(answer.frequency.value)}: p = ${sig(p.re,4)}${p.im<0?'−':'+'}${sig(Math.abs(p.im),4)}i Pa (|p| = ${sig(p.magnitude,4)} Pa, `+
   `${answer.sound_pressure_level?`${sig(answer.sound_pressure_level.value,4)} dB`:'no level'}) ${at}`;}
 return `${W.mode} ${answer.mode} (${frequencyText(answer.frequency.value)}): p = ${sig(answer.acoustic_pressure.value,4)} Pa ${at}`;
}
/** Compare: a pair of one kind's rows [label, A, B, B − A]. */
export function waveCompareRows(a,b){
 const row=(label,x,y,unit)=>[label,x===undefined?'—':`${sig(x)}${unit}`,y===undefined?'—':`${sig(y)}${unit}`,x===undefined||y===undefined?'—':`${sig(y-x)}${unit}`];
 if(a.result!==b.result)return [[W.mixed,'—','—','—']];
 if(isMoistureRecord(a))return moistureCompareRows(a,b,row);
 if(isCellRecord(a))return cellCompareRows(a,b,row);
 if(isRotatingRecord(a))return rotatingCompareRows(a,b,row);
 const va=a.values,vb=b.values;
 if(a.result===DRIVEN_RECORD){
  const by=v=>Object.fromEntries((v.scattering_parameter||[]).map(s=>[`S[${s.port_out}, ${s.port_in}]`,s.magnitude]));
  const sa=by(va),sb=by(vb);
  return [...new Set([...Object.keys(sa),...Object.keys(sb)])].map(k=>row(`|${k}|`,sa[k],sb[k],''));
 }
 if(a.result===INDUCTION_RECORD)return [row(W.induced_power,va.induced_power?.value,vb.induced_power?.value,' W'),
  row(W.tmax,va.temperature_max?.value,vb.temperature_max?.value,' K')];
 if(a.result===MAGNETOSTATICS_RECORD)return [row(W.magnetic_energy,va.magnetic_energy?.value,vb.magnetic_energy?.value,' J'),
  ...Array.from({length:Math.max(va.ports?.length??0,vb.ports?.length??0)},(_,i)=>row(`${W.flux_linkage} ${i+1}`,va.ports?.[i]?.flux_linkage?.value,vb.ports?.[i]?.flux_linkage?.value,' Wb'))];
 if(a.result===EDDY_RECORD)return [row(W.induced_power,va.induced_power?.value,vb.induced_power?.value,' W'),
  row(`|${W.impedance_z}[1, 1]|`,va.impedance_matrix?.[0]?.[0]?.magnitude,vb.impedance_matrix?.[0]?.[0]?.magnitude,' Ω')];
 if(a.result===PIEZO_MODES_RECORD){const ma=va.modes||[],mb=vb.modes||[],out=[];
  for(let i=0;i<Math.max(ma.length,mb.length);i++)out.push(row(`${W.mode} ${i+1}: ${W.resonant}`,ma[i]?.resonant_frequency?.value,mb[i]?.resonant_frequency?.value,' Hz'),
   row(`${W.mode} ${i+1}: ${W.antiresonant}`,ma[i]?.antiresonant_frequency?.value,mb[i]?.antiresonant_frequency?.value,' Hz'));
  return out;}
 if(a.result===MOVING_RECORD){const ma=va.motions||{},mb=vb.motions||{};
  return [row(W.conductor_loss,va.conductor_loss?.value,vb.conductor_loss?.value,' W'),
   ...[...new Set([...Object.keys(ma),...Object.keys(mb)])].map(n=>row(`${W.motion_body} ${n}: ${W.body_loss}`,ma[n]?.loss?.value,mb[n]?.loss?.value,' W'))];}
 if(a.result===CONJUGATE_RECORD){const ra=va.temperature_by_region||{},rb=vb.temperature_by_region||{};   // C1
  return [...[...new Set([...Object.keys(ra),...Object.keys(rb)])].map(r=>row(`${W.region} ${r}: ${W.tmax}`,ra[r]?.maximum?.value,rb[r]?.maximum?.value,' K')),
   row(W.pressure_drop,va.pressure_drop?.value,vb.pressure_drop?.value,' Pa')];}
 if(FLOW_RECORDS.includes(a.result)){
  const rate=v=>Object.fromEntries((v.boundaries||[]).map(x=>[x.name,x.flow_rate.value]));
  const ra=rate(va),rb=rate(vb);
  return [...[...new Set([...Object.keys(ra),...Object.keys(rb)])].filter(k=>ra[k]||rb[k]).map(k=>row(`${W.flow_rate}, ${k}`,ra[k],rb[k],' m³/s')),
   row(W.dissipation,va.viscous_dissipation?.value,vb.viscous_dissipation?.value,' W'),
   row(`${W.pressure_range} (max)`,va.maximum_pressure?.value,vb.maximum_pressure?.value,' Pa')];
 }
 if(a.result===TOPOLOGY_RECORD)return [row(W.compliance,va.compliance?.value,vb.compliance?.value,' J'),
  row(W.final_volume,va.final_volume_fraction,vb.final_volume_fraction,''),row(W.updates,va.iterations,vb.iterations,'')];
 if(a.result===PIEZO_HARMONIC_RECORD){const fa=va.frequencies||[],fb=vb.frequencies||[],out=[];
  for(let i=0;i<Math.max(fa.length,fb.length);i++)out.push(row(`|${W.admittance}|, ${W.frequency.toLowerCase()} ${i+1}`,fa[i]?.admittance?.magnitude,fb[i]?.admittance?.magnitude,' S'));
  return out;}
 const fa=va.frequencies||[],fb=vb.frequencies||[],rows=[];
 for(let i=0;i<Math.max(fa.length,fb.length);i++){
  if(a.result===AMODES_RECORD)rows.push(row(`${W.natural_frequency} ${i+1}`,fa[i]?.frequency?.value,fb[i]?.frequency?.value,' Hz'));
  else rows.push(row(`${W.largest_p}, ${W.frequency.toLowerCase()} ${i+1}`,fa[i]?.maximum_acoustic_pressure_amplitude?.value,fb[i]?.maximum_acoustic_pressure_amplitude?.value,' Pa'));
 }
 return rows;
}
/** The notice of a finished run. */
export function waveCompleteText(i,r){
 const first=waveValueRows(r.values,r.result)[0];
 return `Run ${i+1} done: ${kindName(r.document&&entryOf(r.document)?.type)??''}${first?`, ${first[0]} ${first[1]}`:''}.`;
}
/** Whether a kind's values are complex (a static or modal kind has no exp(−iωt) note). */
export const isComplexKind=type=>![MAGNETOSTATICS,PIEZO_MODES,TOPOLOGY,CONJUGATE,...FLOW,MOVING,MOISTURE,HYGROTHERMAL,CELL_STIFFNESS,CELL_CONDUCTIVITY,ROTATING].includes(type);
export const isComplexRecord=r=>![MAGNETOSTATICS_RECORD,PIEZO_MODES_RECORD,TOPOLOGY_RECORD,CONJUGATE_RECORD,...FLOW_RECORDS,MOVING_RECORD,MOISTURE_RECORD,HYGROTHERMAL_RECORD,CELL_STIFFNESS_RECORD,CELL_CONDUCTIVITY_RECORD,ROTATING_RECORD].includes(r?.result);
/** The words under a result quantity (the phase and level notes), or ''. */
export function quantityNote(field){
 if(/phase/.test(field))return W.phase_note;
 if(field==='sound_pressure_level')return W.spl_note;
 if(/^mode_shape/.test(field))return W.shape_relative;
 if(/_density$/.test(field)&&/^(filtered|design)/.test(field))return W.topology_note;
 return '';
}
