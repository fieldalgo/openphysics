// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// 2D physics: the page's shell, which knows no physics. It reads studio-physics2d-run-v1 records (written by
// physics2d_runs.py) and draws them: a field map, arrows and streamlines of the record's vector field, a probe,
// the per-boundary table, the balance and the convergence history. Each problem type is an adapter
// (registerAdapter; workspace-physics2d-flow.mjs is the first): its title, its types, its setters, its tree rows
// and its examples. Every function here works on any adapter's record; the arrow and streamline functions refuse a
// record without a vector field in named words. A record's optional parts (warnings, tables, a field's fixed range,
// ramp and labels; states, a curve and parts of the mesh) are described in physics2d_runs.py.

export const RECORD='studio-physics2d-run-v1';
export const ARROW_SPACING_PX=28;          // the arrow grid's spacing in screen pixels, the same at every zoom
export const STEP_OF_EDGE=0.25;            // a streamline step: a quarter of the median edge length
export const MAX_STREAMLINE_STEPS=3000;
export const BARYCENTRIC_TOLERANCE=1e-12;
export const FLAT_OF_SCALE=1e-12;          // a field whose range is at most this share of its scale is round-off

export const STRINGS=Object.freeze({
 en:Object.freeze({app:'2D physics',card_status:'Problem types on a 2D mesh',
  card_description:'Open a 2D example or document, edit its values, run it, and read its fields and boundaries.',
  page_scope:'Problem types: {types}. Shapes are edited in the document; the page edits values.',
  problem_types:'Problem types',open_example:'Open example',open_file:'Open document',save_session:'Save session',
  open_session:'Open session',run:'Run',running:'Running…',cancel:'Cancel',cancelled:'Run cancelled; no result was kept.',
  field:'Colour by',arrows:'Arrows',streamlines:'Streamlines',clear_streamlines:'Clear streamlines',
  run_name:'Run {n}',replace_back:'Bring back {title}',replaced_note:'{title} was replaced; it is kept with its runs until another model replaces this one or this one is edited.',brought_back:'Brought back {title} with its runs.',compare_title:'Compare two runs',compare_with:'Compare with',compare_off:'not compared',compare_head:'{a} (a) against {b} (b){at}',compare_at:', {a_at} against {b_at}',
  compare_kinds:'{a} and {b} are of different kinds: they are not compared.',compare_no_instant:'{b} has no instant at the shown time: nothing is compared there.',compare_no_frequency:'{b} was not solved at the shown frequency: nothing is compared there.',compare_bands:'{name} in one-third octave bands, a against b',
  compare_mesh_counts:'the meshes differ ({na} nodes, {ta} triangles against {nb} nodes, {tb} triangles)',compare_mesh_positions:'the meshes differ (the same counts, other node positions)',
  compare_no_field:'No difference field: {why}. A cut line draws both runs on one line, each read on its own mesh.',
  compare_stale:'Out of date: {runs} ran on an earlier version of the document.',compare_show:'Show b − a on the map',compare_shown:'The map shows b − a ({b} minus {a}), colour range symmetric about zero.',compare_shown_none:'{why} The map, the probe and the cut line are empty for it.',compare_fields_left:'No difference for: {fields}.',compare_no_difference:'{field} has no difference b − a: {why}.',compare_why_absent:'{run} holds no values of it here',compare_why_labels:'names, not numbers',compare_why_order:'the two runs give it in another order',compare_why_mask:'the two runs have values at other places',
  compare_values:'Values, a against b',compare_boundaries:'Boundaries, a against b',compare_diff:'b − a',compare_percent:'(b − a) / |a|',
  compare_only_a:'in {a} only',compare_only_b:'in {b} only',compare_units:'units differ: {ua} against {ub}',compare_not_compared:'Columns in one run only, or with other units, are not compared: {keys}.',
  compare_percent_note:'The percent is blank where |a| is below 1e-12 of the largest |value| of that quantity in {a}.',compare_cut:'{field} along the cut line: {a} solid, {b} dashed.',compare_cut_none:'{field} is not drawn for both runs along the cut line: {why}.',
  cut_title:'Cut line',cut_from:'From',cut_to:'To',cut_draw:'Draw',cut_clear:'Clear',cut_click:'cut line (two clicks)',cut_csv:'Download CSV',
  cut_summary:'{n} samples along {length} m · {gaps} stretch(es) outside the body, left empty · {interfaces} region crossing(s), one row per side',
  cut_order:'{field}: {order}',cut_first:'Cut line from ({x}, {y}) m: click its end.',cut_none:'The line does not cross the body: nothing to read.',
  cut_crossing:'{from} | {to} at s = {s} m',cut_help:'Type the end points (m) or choose "cut line" and click the map twice. Values are read with each field\'s own shape functions.',
  click_mode:'A click',progress:'t = {t} s of {end} s · {accepted} steps accepted ({rejected} rejected) · {seconds} s',progress_open:'t = {t} s · {accepted} steps accepted ({rejected} rejected) · {seconds} s',click_seed_label:'places a seed of {label}',clear_label:'Clear {label}',click_probe:'reads a value',click_seed:'places a streamline seed',
  probe:'Click the field to read a value',outside:'Outside the mesh.',boundaries:'Boundaries',balance:'Balance',
  balance_line:'sum of the outward flow rates {sum} {unit}; {ratio} of the largest inflow ({inflow} {unit})',
  balance_none:'sum {sum} {unit}; no inflow',
  balance_energy:'source {source} {unit} + heat in by conduction {conductive} {unit} − enthalpy out {enthalpy} {unit} = {sum} {unit}; {ratio} of the largest term',
  balance_source:'sum of the outward flow rates {sum} {unit} − source {source} {unit} = {net} {unit}; {ratio} of the largest inflow ({inflow} {unit})',
  balance_source_only:'sum of the outward flow rates {sum} {unit} − source {source} {unit} = {net} {unit}; {ratio} of the source (no inflow through a boundary)',
  range_note_fixed:'Colour range fixed at {min} to {max} {unit}',warnings:'Warnings',warning_at:'at {path}',time:'Time',over_time:'Over time',history_range:'History',history_all:'all instants',history_from:'from the shown instant',history_from_note:'from {at}',isoline:'{name}: {field} = {level}{unit} (the white and black line)',isoline_above:'No {name} here: {field} is at or above {level}{unit} everywhere.',isoline_below:'No {name} here: {field} is below {level}{unit} everywhere.',time_label:'t = {t} {unit} (instant {k} of {n})',kept_instants:'fields, boundary rows and values kept at {n} of {m} instants (evenly spaced); the Over time history has every instant',colour_range:'Colour range',range_all:'over all {n} instants',range_instant:'at this instant',range_note_all:'Colour range over all {n} instants: {min} to {max} {unit}',range_note_instant:'Colour range at this instant: {min} to {max} {unit}',sweep:'Bias point',over_sweep:'Current–voltage',sweep_equilibrium:'equilibrium (every contact at 0 V)',sweep_label:'bias point {k} of {m}: {voltages}',kept_points:'fields kept at {n} of {m} points (evenly spaced); the currents and the values have every point',range_all_points:'over all {n} points',range_point:'at this point',range_note_all_points:'Colour range over all {n} points: {min} to {max} {unit}',range_note_point:'Colour range at this point: {min} to {max} {unit}',log_note:'Log scale; values below {floor} {unit} are drawn at the floor (the probe reads the true value).',masked:'no value ({note})',below_rounding:'below rounding (scale {scale} {unit})',below_rounding_mark:'under the rounding bound: rounding noise, not leakage',row_notes:'Notes',balance_current:'currents balance to {imbalance} {unit}; bound {bound} {unit}',balance_charge:'inward currents sum to {sum} {unit}; relative charge balance {ratio}',iv_below:'grey: under the rounding bound (at the bottom edge, not in the range)',iv_negative:'hollow and dashed: negative current',iv_zero:'{name}: 0 {unit} at every point',iv_none:'every current is below its rounding scale',iv_axis:'{x}; log10 |I| ({unit})',stopped_title:'The bias sweep stopped',stopped_failed:'Failed: {point} ({voltages}).',stopped_last:'Last converged: {last}.',stopped_next_up:'Next step: end the sweep of {contact} at or below {last} V, its last converged voltage.',stopped_next_down:'Next step: end the sweep of {contact} at or above {last} V, its last converged voltage.',history:'Convergence',values:'Values',stale:'Run {n} does not match the model',
  current:'Run {n} matches the model',refused:'Refused',estimate:'Estimate before the run: about {triangles} triangles, about {seconds} s',estimate_floor:'Estimate before the run: about {triangles} triangles, at least about {seconds} s (no estimate of the longest time)',
  estimate_triangles:'Estimate before the run: about {triangles} triangles',mesh_lines:'Mesh',component:'component',
  view_help_scalar:'Arrow keys pan, + and − zoom, Enter reads the value at the centre.',history_step:'step {first} to {last}',
  flat_field:'{field} is zero to round-off (|values| ≤ {size} {unit}, below 1e-12 of the flow\'s scale): drawn in one colour.',
  uniform_field:'{field} is uniform: {value} {unit} everywhere (its range is below 1e-12 of its size): drawn in one colour.',
  zoom_in:'Zoom in',zoom_out:'Zoom out',zoom_reset:'Fit',view_help:'Arrow keys pan, + and − zoom, Enter places a streamline seed at the centre.',
  no_vector:'This record has no vector field; arrows and streamlines need one ({fields} are scalar fields).',
  scalar_field:'{field} is a scalar field; arrows and streamlines draw the record\'s vector field.',
  replace_model:'Opening another model replaces {title}{what}. Open it?',replace_runs:' and its {n} run(s), which no file holds',
  replace_runs_edits:', edited since it was opened, and its {n} run(s), which no file holds',replace_edits:', edited since it was opened',replace_typed:', with text typed and not applied',
  replace_kept:'{title} and its runs are kept.',not_run_pending:'Not run: {what} holds a value that is not applied and is refused: {detail}',
  applied_first:'Applied first: {what} (typed and not applied before Run).',
  saved:'Saved {file}',opened:'Opened {file}',run_elsewhere:'A run of an earlier document finished; its result was not kept.',confirm_run:'This run takes about {seconds} s (an estimate from runs on one machine). Run it?',confirm_yes:'Run',confirm_no:'Not now',confirm_declined:'Not run.',run_refused_edited:'The run of this document before your last edit was refused: {detail} The document has changed since, so nothing is marked; run it again to check the current one.',no_run:'No run yet.',run_done:'Run {n} complete ({seconds} s).',
  balance_force:'applied {applied} {unit}, reaction {reaction} {unit}, imbalance {imbalance} {unit}',
  contact_profile:'Along {pair}',profile_note:'Against the arc length along the slave surface from its first node (m), at the shown step; one curve per chain of the surface, never joined across a gap.',
  profile_pressure:'contact pressure',probe_at:'at {x} = {xv} m, {y} = {yv} m',profile_axis:'s (m), 0 to {s}',profile_dashed:'dashed',profile_right:'right, dotted',profile_chains:'{n} chain(s)',profile_gap:'gap',profile_traction:'tangential traction',profile_chain:'chain {k} of {n}',
  mark_open:'open',mark_contact:'in contact',mark_stick:'stick',mark_slip:'slip',mark_unpaired:'unpaired',
  marks_legend:'{pair}: {counts}',profile_max:'largest contact pressure {value} {unit}',
  fields_not_kept_time:'the fields of this instant were not kept',fields_not_kept_sweep:'the fields of this point were not kept',fields_not_kept_path:'the fields of this step were not kept',fields_not_kept_frequency:'the fields of this frequency were not kept',
  fields_at_time:'fields kept at {n} of {m} instants; the rows and values have every instant',fields_at_sweep:'fields kept at {n} of {m} points; the rows and values have every point',fields_at_path:'fields kept at {n} of {m} steps; the rows and values have every step',fields_at_frequency:'fields kept at {n} of {m} frequencies; the rows, the balance and the graph have every frequency',
  last_step_only:'{field} is given at the last step only',deformation_scale:'Deformation scale',deformed:'deformed ×{s}',
  deformation_probe:'{title} = ({x}, {y}) {unit} (at the undeformed position)',load_step:'Load step',path_label:'step {k} of {m}: load factor {f}',path_moved:'{pair} moved ({x}, {y}) mm',kept_steps:'fields kept at {n} of {m} steps (evenly spaced); the rows and the values have every step',
  range_all_steps:'over all {n} steps',range_step:'at this step',range_note_all_steps:'Colour range over all {n} steps: {min} to {max} {unit}',range_note_step:'Colour range at this step: {min} to {max} {unit}',
  p2_note:'A quadratic (P2) field: exact at the vertices and edge midpoints, drawn linear on each triangle\'s four sub-triangles; the probe reads the same sub-triangle.',
  balance_power:'input {input} {unit} = viscous {viscous} + thermal {thermal} + absorbed at the impedances {absorbed}{porous}{plates}{screens} {unit}; closure {ratio}',balance_power_porous:' + porous {porous}',balance_power_plates:' + perforated plates {plates}',balance_power_screens:' + screens {screens}',balance_power_ok:': balances (at most {bound})',balance_power_off:', above {bound}: it does not balance',
  bands_title:'{name} per one-third octave band',band:'Band (Hz)',band_note:'Remark',over_frequency:'Over frequency',spectrum_axis:'{label} ({unit}), {lo} to {hi}{log}',spectrum_log:'; log scale',spectrum_gap:'no value at {x} {unit}',
  frequency:'Frequency',frequency_label:'f = {f} {unit} (frequency {k} of {n})',kept_frequencies:'fields kept at {n} of {m} frequencies (evenly spaced); the rows and the graph have every frequency',range_all_frequencies:'over all {n} frequencies',range_frequency:'at this frequency',range_note_all_frequencies:'Colour range over all {n} frequencies: {min} to {max} {unit}',range_note_frequency:'Colour range at this frequency: {min} to {max} {unit}',
  run_warned:'Run {n} ended with {warnings} warning(s), listed with its result ({seconds} s).',
  still_running:'Still running after 15 minutes. Cancel ends it.',
  run_left:'The run of the document open before was cancelled.',no_answer:'The Studio server does not answer; the run\'s state is not known.',
  older_session:'This 2D physics session holds a {kind} record, which this Studio does not run; it runs {kinds}.',
  seed_stopped:'Streamline from ({x}, {y}): {steps} steps, stopped {why}.',
  flat_part:'{field} is zero to round-off (|values| ≤ {size} {unit}, below 1e-12 of the largest vector of this field): drawn in one colour.',
  no_value:'{field} has no value here.',group:'State',
  curve_help:'Click the curve or use the arrow keys to read a point.',curve_point:'Point {k} of {n}: {values}; {state}',
  curve_stable:'stable',curve_unstable:'not stable',
  why_wall:'at a boundary',why_steps:'after the step limit',why_length:'after the length limit',why_stagnation:'where the velocity vanishes'}),
 ko:Object.freeze({app:'2D 물리',card_status:'2D 메시 위의 문제 종류',
  card_description:'2D 예제나 문서를 열고 값을 고쳐 실행한 뒤, 장과 경계의 값을 읽습니다.',
  page_scope:'문제 종류: {types}. 모양은 문서에서 고치고, 이 페이지는 값을 고칩니다.',
  problem_types:'문제 종류',open_example:'예제 열기',open_file:'문서 열기',save_session:'세션 저장',
  open_session:'세션 열기',run:'실행',running:'실행 중…',cancel:'취소',cancelled:'실행을 취소했습니다. 결과는 남지 않습니다.',
  field:'색칠 기준',arrows:'화살표',streamlines:'유선',clear_streamlines:'유선 지우기',
  run_name:'실행 {n}',replace_back:'{title} 되살리기',replaced_note:'{title}을 바꿨습니다. 다른 모델이 이 모델을 바꾸거나 이 모델을 고치기 전까지 그 실행과 함께 남겨 둡니다.',brought_back:'{title}을 그 실행과 함께 되살렸습니다.',compare_title:'두 실행 비교',compare_with:'비교할 실행',compare_off:'비교 안 함',compare_head:'{a}(a) 대 {b}(b){at}',compare_at:', {a_at} 대 {b_at}',
  compare_kinds:'{a}와 {b}는 종류가 달라 비교하지 않습니다.',compare_no_instant:'{b}에는 보이는 시각의 순간이 없어 그 순간은 비교하지 않습니다.',compare_no_frequency:'{b}는 보이는 주파수에서 풀지 않아 그 주파수는 비교하지 않습니다.',compare_bands:'1/3 옥타브 대역의 {name}, a 대 b',
  compare_mesh_counts:'메시가 다릅니다(절점 {na}개, 삼각형 {ta}개 대 절점 {nb}개, 삼각형 {tb}개)',compare_mesh_positions:'메시가 다릅니다(개수는 같고 절점 위치가 다름)',
  compare_no_field:'차이 장 없음: {why}. 자르는 선이 두 실행을 한 선 위에 그리며, 각각 자기 메시에서 읽습니다.',
  compare_stale:'오래됨: {runs}은 문서의 이전 판으로 실행했습니다.',compare_show:'지도에 b − a 보이기',compare_shown:'지도는 b − a({b} 빼기 {a})이며 색 범위는 0을 가운데 둔 대칭입니다.',compare_shown_none:'{why} 이 장의 지도, 탐침, 자르는 선은 비어 있습니다.',compare_fields_left:'차이를 내지 않는 장: {fields}.',compare_no_difference:'{field}에는 차이 b − a가 없습니다: {why}.',compare_why_absent:'{run}에 여기서의 값이 없음',compare_why_labels:'수가 아니라 이름',compare_why_order:'두 실행이 다른 차수로 줌',compare_why_mask:'두 실행에서 값이 있는 곳이 다름',
  compare_values:'값, a 대 b',compare_boundaries:'경계, a 대 b',compare_diff:'차이 b − a',compare_percent:'백분율 (b − a) / |a|',
  compare_only_a:'{a}에만 있음',compare_only_b:'{b}에만 있음',compare_units:'단위가 다름: {ua} 대 {ub}',compare_not_compared:'한 실행에만 있거나 단위가 다른 열은 비교하지 않습니다: {keys}.',
  compare_percent_note:'|a|가 {a}에서 그 양의 가장 큰 |값|의 1e-12보다 작으면 백분율은 빈칸입니다.',compare_cut:'자르는 선을 따른 {field}: {a} 실선, {b} 점선.',compare_cut_none:'{field}은(는) 자르는 선 위에 두 실행을 함께 그리지 않습니다: {why}.',
  cut_title:'자르는 선',cut_from:'시작',cut_to:'끝',cut_draw:'그리기',cut_clear:'지우기',cut_click:'자르는 선(두 번 클릭)',cut_csv:'CSV 받기',
  cut_summary:'{length} m를 따라 표본 {n}개 · 몸 밖 구간 {gaps}개는 비움 · 영역 경계 {interfaces}곳은 쪽마다 한 줄',
  cut_order:'{field}의 차수: {order}',cut_first:'자르는 선 시작 ({x}, {y}) m: 끝을 클릭하세요.',cut_none:'선이 몸을 지나지 않습니다. 읽을 값이 없습니다.',
  cut_crossing:'s = {s} m에서 {from} | {to}',cut_help:'끝점 좌표(m)를 적거나 "자르는 선"을 골라 지도를 두 번 클릭하세요. 값은 장마다 그 모양 함수로 읽습니다.',
  click_mode:'클릭하면',progress:'t = {t} s / {end} s · 받아들인 걸음 {accepted}개(버린 걸음 {rejected}개) · {seconds} s',progress_open:'t = {t} s · 받아들인 걸음 {accepted}개(버린 걸음 {rejected}개) · {seconds} s',click_seed_label:'{label}의 시작점을 놓음',clear_label:'{label} 지우기',click_probe:'값을 읽음',click_seed:'유선 시작점을 놓음',
  probe:'장을 눌러 값을 읽으세요',outside:'메시 밖입니다.',boundaries:'경계',balance:'수지',
  balance_line:'바깥 방향 유량의 합 {sum} {unit}; 가장 큰 유입({inflow} {unit})의 {ratio}',
  balance_none:'합 {sum} {unit}; 유입 없음',
  balance_energy:'발열 {source} {unit} + 전도로 들어온 열 {conductive} {unit} − 나간 엔탈피 {enthalpy} {unit} = {sum} {unit}; 가장 큰 항의 {ratio}',
  balance_source:'바깥 방향 유량의 합 {sum} {unit} − 유체 원천 {source} {unit} = {net} {unit}; 가장 큰 유입({inflow} {unit})의 {ratio}',
  balance_source_only:'바깥 방향 유량의 합 {sum} {unit} − 유체 원천 {source} {unit} = {net} {unit}; 원천의 {ratio}(경계로 들어오는 유입 없음)',
  range_note_fixed:'색 범위 고정: {min}–{max} {unit}',warnings:'경고',warning_at:'위치 {path}',time:'시간',over_time:'시간에 따라',history_range:'이력',history_all:'모든 순간',history_from:'보이는 순간부터',history_from_note:'{at}부터',isoline:'{name}: {field} = {level}{unit} (흰색과 검은색 선)',isoline_above:'여기에는 {name}이 없습니다: {field}가 모든 곳에서 {level}{unit} 이상입니다.',isoline_below:'여기에는 {name}이 없습니다: {field}가 모든 곳에서 {level}{unit}보다 낮습니다.',time_label:'t = {t} {unit} ({n}개 중 {k}번째 순간)',kept_instants:'장, 경계 행, 값은 {m}개 순간 중 {n}개만 남김(고르게); 시간에 따라의 이력은 모든 순간',colour_range:'색 범위',range_all:'{n}개 순간 전체',range_instant:'이 순간',range_note_all:'{n}개 순간 전체의 색 범위: {min}–{max} {unit}',range_note_instant:'이 순간의 색 범위: {min}–{max} {unit}',sweep:'바이어스 점',over_sweep:'전류–전압',sweep_equilibrium:'평형(모든 접점 0 V)',sweep_label:'{m}개 중 {k}번째 바이어스 점: {voltages}',kept_points:'장은 {m}개 점 중 {n}개만 남김(고르게); 전류와 값은 모든 점',range_all_points:'{n}개 점 전체',range_point:'이 점',range_note_all_points:'{n}개 점 전체의 색 범위: {min}–{max} {unit}',range_note_point:'이 점의 색 범위: {min}–{max} {unit}',log_note:'로그 눈금; {floor} {unit}보다 작은 값은 바닥 색으로 그립니다(탐침은 참값을 읽음).',masked:'값 없음({note})',below_rounding:'반올림 아래(척도 {scale} {unit})',below_rounding_mark:'반올림 한계 아래: 누설이 아니라 반올림 잡음',row_notes:'비고',balance_current:'전류 균형 {imbalance} {unit}; 한계 {bound} {unit}',balance_charge:'들어오는 전류의 합 {sum} {unit}; 상대 전하 수지 {ratio}',iv_below:'회색: 반올림 한계 아래(아래 가장자리, 범위에 넣지 않음)',iv_negative:'속 빈 점과 점선: 음의 전류',iv_zero:'{name}: 모든 점에서 0 {unit}',iv_none:'모든 전류가 반올림 척도 아래입니다',iv_axis:'{x}; 전류 log10 |I| ({unit})',stopped_title:'바이어스 훑기가 멈췄습니다',stopped_failed:'실패: {point} ({voltages}).',stopped_last:'마지막으로 수렴한 점: {last}.',stopped_next_up:'다음 단계: {contact}의 훑기를 마지막으로 수렴한 전압 {last} V 이하에서 끝내세요.',stopped_next_down:'다음 단계: {contact}의 훑기를 마지막으로 수렴한 전압 {last} V 이상에서 끝내세요.',history:'수렴',values:'값',stale:'실행 {n}은 모델과 맞지 않습니다',
  current:'실행 {n}은 모델과 맞습니다',refused:'거부됨',estimate:'실행 전 추정: 삼각형 약 {triangles}개, 약 {seconds}초',estimate_floor:'실행 전 추정: 삼각형 약 {triangles}개, 적어도 약 {seconds}초(가장 긴 시간은 추정하지 않음)',
  estimate_triangles:'실행 전 추정: 삼각형 약 {triangles}개',mesh_lines:'메시',component:'성분',
  view_help_scalar:'화살표 키로 이동, + 와 − 로 확대·축소, Enter로 가운데의 값을 읽습니다.',history_step:'{first}단계부터 {last}단계까지',
  flat_field:'{field}는 반올림 오차 수준에서 0입니다(|값| ≤ {size} {unit}, 유동 척도의 1e-12 미만): 한 색으로 그립니다.',
  uniform_field:'{field}는 고르게 {value} {unit}입니다(범위가 크기의 1e-12 미만): 한 색으로 그립니다.',
  zoom_in:'확대',zoom_out:'축소',zoom_reset:'맞춤',view_help:'화살표 키로 이동, + 와 − 로 확대·축소, Enter로 가운데에 유선 시작점을 놓습니다.',
  no_vector:'이 기록에는 벡터장이 없습니다. 화살표와 유선에는 벡터장이 필요합니다({fields}는 스칼라장).',
  scalar_field:'{field}는 스칼라장입니다. 화살표와 유선은 기록의 벡터장을 그립니다.',
  replace_model:'다른 모델을 열면 {title}{what} 바뀝니다. 열까요?',replace_runs:'와 파일에 없는 실행 {n}개가',
  replace_runs_edits:'(연 뒤에 고침)와 파일에 없는 실행 {n}개가',replace_edits:'(연 뒤에 고침)이',replace_typed:'(적고 적용하지 않은 글이 있음)이',
  replace_kept:'{title}과 그 실행을 그대로 두었습니다.',not_run_pending:'실행하지 않음: {what}에 적용하지 않은 값이 있고 거부되었습니다: {detail}',
  applied_first:'먼저 적용함: {what}(실행 전에 적고 적용하지 않음).',
  saved:'{file} 저장함',opened:'{file} 열었음',run_elsewhere:'앞서 연 문서의 실행이 끝났습니다. 그 결과는 남기지 않았습니다.',confirm_run:'이 실행은 약 {seconds}초 걸립니다(한 기계에서 잰 실행으로 얻은 추정). 실행할까요?',confirm_yes:'실행',confirm_no:'지금은 안 함',confirm_declined:'실행하지 않았습니다.',run_refused_edited:'마지막으로 고치기 전 이 문서의 실행이 거절되었습니다: {detail} 그 뒤 문서가 바뀌었으므로 아무 행도 표시하지 않았습니다. 지금 문서를 확인하려면 다시 실행하십시오.',no_run:'아직 실행하지 않았습니다.',run_done:'실행 {n} 끝({seconds}초).',
  balance_force:'가한 힘 {applied} {unit}, 반력 {reaction} {unit}, 불균형 {imbalance} {unit}',
  contact_profile:'{pair}을 따라',profile_note:'종속면의 첫 절점부터 잰 호 길이(m)에 대해, 보인 걸음에서. 면의 이어진 부분마다 곡선 하나이고, 틈을 건너 잇지 않습니다.',
  profile_pressure:'접촉 압력',probe_at:'{x} = {xv} m, {y} = {yv} m에서',profile_axis:'s (m), 0부터 {s}까지',profile_dashed:'점선',profile_right:'오른쪽, 점점선',profile_chains:'사슬 {n}개',profile_gap:'간격',profile_traction:'접선 견인',profile_chain:'{n}개 중 {k}번째 부분',
  mark_open:'열림',mark_contact:'접촉',mark_stick:'붙음',mark_slip:'미끄럼',mark_unpaired:'짝 없음',
  marks_legend:'{pair}: {counts}(절점 수)',profile_max:'가장 큰 접촉 압력 {value} {unit}',
  fields_not_kept_time:'이 순간의 장은 남기지 않았습니다',fields_not_kept_sweep:'이 점의 장은 남기지 않았습니다',fields_not_kept_path:'이 걸음의 장은 남기지 않았습니다',fields_not_kept_frequency:'이 주파수의 장은 남기지 않았습니다',
  fields_at_time:'장은 {m}개 순간 중 {n}개만 남김; 행과 값은 모든 순간',fields_at_sweep:'장은 {m}개 점 중 {n}개만 남김; 행과 값은 모든 점',fields_at_path:'장은 {m}걸음 중 {n}걸음만 남김; 행과 값은 모든 걸음',fields_at_frequency:'장은 {m}개 주파수 중 {n}개만 남김; 행, 수지, 그래프는 모든 주파수',
  last_step_only:'{field}는 마지막 걸음에서만 주어집니다',deformation_scale:'변형 배율',deformed:'변형 ×{s}',
  deformation_probe:'{title} = ({x}, {y}) {unit} (변형 전 위치에서)',load_step:'하중 걸음',path_label:'{m}걸음 중 {k}번째: 하중 계수 {f}',path_moved:'{pair} 이동 ({x}, {y}) mm',kept_steps:'장은 {m}걸음 중 {n}걸음만 남김(고르게); 행과 값은 모든 걸음',
  range_all_steps:'{n}걸음 전체',range_step:'이 걸음',range_note_all_steps:'{n}걸음 전체의 색 범위: {min}–{max} {unit}',range_note_step:'이 걸음의 색 범위: {min}–{max} {unit}',
  p2_note:'2차(P2) 장: 꼭짓점과 변 중점에서 정확하며, 삼각형마다 네 작은 삼각형 위에서 선형으로 그립니다. 탐침도 같은 작은 삼각형을 읽습니다.',
  balance_power:'입력 {input} {unit} = 점성 {viscous} + 열 {thermal} + 임피던스에서 흡수 {absorbed}{porous}{plates}{screens} {unit}; 닫힘 {ratio}',balance_power_porous:' + 다공성 {porous}',balance_power_plates:' + 타공판 {plates}',balance_power_screens:' + 스크린 {screens}',balance_power_ok:': 맞음({bound} 이하)',balance_power_off:', {bound}보다 큼: 맞지 않음',
  bands_title:'1/3 옥타브 대역의 {name}',band:'대역(Hz)',band_note:'비고',over_frequency:'주파수에 따라',spectrum_axis:'{label}({unit}), {lo}부터 {hi}까지{log}',spectrum_log:'; 로그 눈금',spectrum_gap:'{x} {unit}에서 값 없음',
  frequency:'주파수',frequency_label:'f = {f} {unit} ({n}개 중 {k}번째 주파수)',kept_frequencies:'장은 {m}개 주파수 중 {n}개만 남김(고르게); 행과 그래프는 모든 주파수',range_all_frequencies:'{n}개 주파수 전체',range_frequency:'이 주파수',range_note_all_frequencies:'{n}개 주파수 전체의 색 범위: {min}–{max} {unit}',range_note_frequency:'이 주파수의 색 범위: {min}–{max} {unit}',
  run_warned:'실행 {n}이 경고 {warnings}개와 함께 끝났습니다. 경고는 결과와 함께 있습니다({seconds}초).',
  still_running:'15분이 지났고 아직 실행 중입니다. 취소를 누르면 끝냅니다.',
  run_left:'앞서 열었던 문서의 실행을 취소했습니다.',no_answer:'Studio 서버가 답하지 않아 실행의 상태를 알 수 없습니다.',
  older_session:'이 2D 물리 세션에는 {kind} 기록이 있는데, 이 Studio는 그 종류를 실행하지 않습니다. 실행하는 종류: {kinds}.',
  seed_stopped:'({x}, {y})에서 시작한 유선: {steps}단계, {why} 멈춤.',
  flat_part:'{field}는 반올림 오차 수준에서 0입니다(|값| ≤ {size} {unit}, 이 장의 가장 긴 벡터의 1e-12 미만): 한 색으로 그립니다.',
  no_value:'{field}: 여기에는 값이 없습니다.',group:'상태',
  curve_help:'곡선을 누르거나 화살표 키로 한 점의 값을 읽습니다.',curve_point:'{n}개 중 {k}번째 점: {values}; {state}',
  curve_stable:'안정',curve_unstable:'안정하지 않음',
  why_wall:'경계에서',why_steps:'단계 한도에서',why_length:'길이 한도에서',why_stagnation:'속도가 없는 곳에서'}),
});
export const W=STRINGS.en;
export const words=(key,vars={})=>String(W[key]??key).replace(/\{(\w+)\}/g,(_,k)=>String(vars[k]??''));
export const sig=(v,n=6)=>Number(Number(v).toPrecision(n));
const fail=message=>{throw new Error(message);};
const isObject=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);

// -- adapters: {id, title, types, words: {en, ko}, examplesUrl, treeRows(doc, refusal), settings…}
const ADAPTERS=new Map();
export function registerAdapter(adapter){
 for(const key of ['id','title','types'])if(adapter?.[key]===undefined)fail(`A 2D physics adapter gives its ${key}.`);
 ADAPTERS.set(adapter.id,adapter);return adapter;
}
export const adapters=()=>[...ADAPTERS.values()];
export const typesOf=()=>adapters().flatMap(a=>a.types);
export function entryOf(doc){
 const physics=doc?.physics;
 if(!isObject(physics)||Object.keys(physics).length!==1)fail('A 2D physics document has one physics entry.');
 const [name,e]=Object.entries(physics)[0];
 if(!isObject(e))fail('The physics entry is an object with a type.');
 return {name,e};
}
export function adapterFor(doc){
 const {e}=entryOf(doc),a=adapters().find(x=>x.types.includes(e.type));
 if(!a)fail(`The 2D physics page runs ${typesOf().join(', ')}; this entry's type is ${JSON.stringify(e.type)}.`);
 return a;
}
export const adapterById=id=>ADAPTERS.get(id)??fail(`No 2D physics adapter ${JSON.stringify(id)}; the page has ${[...ADAPTERS.keys()].join(', ')}.`);

// -- documents: one canonical text, so a record names the document it was run on
export function canonicalJson(value){
 if(Array.isArray(value))return `[${value.map(canonicalJson).join(',')}]`;
 if(isObject(value))return `{${Object.keys(value).sort().map(k=>`${JSON.stringify(k)}:${canonicalJson(value[k])}`).join(',')}}`;
 return JSON.stringify(value);
}
/** Whether a record was run on this document (F7): the shown results are labelled out of date otherwise. */
export const matches=(record,doc)=>!!record&&!!doc&&canonicalJson(record.document)===canonicalJson(doc);
export const staleLabel=(record,doc,n)=>matches(record,doc)?words('current',{n}):words('stale',{n});

// -- records
function bytesOf(b64){
 if(typeof b64!=='string')fail('A record array is a base64 string.');
 const s=atob(b64),out=new Uint8Array(s.length);for(let i=0;i<s.length;i++)out[i]=s.charCodeAt(i);return out;
}
// each typed array gets its own buffer, sliced by byteOffset: a view never reads past its bytes
export const f64=b64=>{const b=bytesOf(b64);if(b.length%8)fail('A float64 array has a whole number of values.');return new Float64Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const f32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('A float32 array has a whole number of values.');return new Float32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
export const u32=b64=>{const b=bytesOf(b64);if(b.length%4)fail('An index array has a whole number of values.');return new Uint32Array(b.buffer.slice(b.byteOffset,b.byteOffset+b.byteLength));};
const WARNING_KEYS=['code','path','message'];
export const isRecord=r=>isObject(r)&&r.result===RECORD&&typeof r.adapter==='string'&&isObject(r.mesh)&&Array.isArray(r.fields);
export function checkRecord(r,what='The record'){
 if(!isRecord(r))fail(`${what} is not a ${RECORD} record.`);
 const m=r.mesh,n=m.node_count;
 if(!Number.isInteger(n)||f64(m.nodes).length!==2*n)fail(`${what}'s mesh nodes do not match its node count.`);
 const t=u32(m.triangles);if(t.length!==3*m.triangle_count)fail(`${what}'s triangles do not match their count.`);
 for(const f of r.fields){const v=f32(f.values),want=f.where==='triangles'?m.triangle_count:n+(f.interpolation==='p2'?m.edge_count:0);
  if(f.interpolation!==undefined&&!(f.interpolation==='p2'&&f.where==='nodes'&&Number.isInteger(m.edge_count)&&typeof m.edges==='string'&&u32(m.edges).length===2*m.edge_count))
   fail(`${what}'s field ${f.name} is a P2 field at the nodes and edge midpoints of the mesh's edges, or has no interpolation.`);
  if(v.length!==want)fail(`${what}'s field ${f.name} has ${v.length} values, not ${want}.`);}
 if(r.vector){const p=r.vector.interpolation,v=f32(r.vector.values),want=2*(p==='p0'?m.triangle_count:n+(p==='p2'?m.edge_count:0));
  if(v.length!==want)fail(`${what}'s vector field has ${v.length} values, not ${want}.`);}
 if(r.warnings!==undefined&&r.warnings!==null){
  if(!Array.isArray(r.warnings))fail(`${what}'s warnings are a list.`);
  for(const w of r.warnings)if(!isObject(w)||WARNING_KEYS.some(k=>typeof w[k]!=='string'&&!(k==='path'&&w[k]===null))||!['undefined','string'].includes(typeof (w.acknowledged??undefined)))
   fail(`${what}'s warnings each give a code, a path (or null) and a message.`);}
 if(r.balance&&r.balance.what!==undefined&&!['flow','energy','current','charge','force','power'].includes(r.balance.what))fail(`${what}'s balance is of flow or energy, not ${JSON.stringify(r.balance.what)}. A sweep's balance may also be of current; an electrochemistry run's of charge; a contact run's of force.`);
 for(const f of r.fields){
  if(f.colour!==undefined&&!(f.colour==='log'&&Number.isFinite(f.floor)&&f.floor>0))fail(`${what}'s field ${f.name} has a log colour scale with a floor above 0, or none.`);
  if(f.range!==undefined&&!fixedRange(f))fail(`${what}'s field ${f.name} gives a colour range of two numbers, the first below the second.`);
  if(f.mask!==undefined&&!(r.masks?.[f.mask]&&typeof r.masks[f.mask].nodes==='string'))fail(`${what}'s field ${f.name} names a mask ${JSON.stringify(f.mask)} it does not have.`);
  if(f.no_value_at!==undefined&&!(Array.isArray(f.no_value_at)&&f.no_value_at.every(k=>Number.isInteger(k)&&k>=0&&k<Math.max(1,instantsOf(r)))))fail(`${what}'s field ${f.name} lists the instants it has no value at as whole numbers of its instants.`);}
 if(r.deformation!==undefined&&r.deformation!==null){const v=f32(r.deformation.values);
  if(v.length!==2*n)fail(`${what}'s deformation has ${v.length} values, not ${2*n} (x and y at each node).`);
  if(r.vector)fail(`${what} has a deformation and a vector field: a displacement is not drawn as arrows.`);}
 if(r.contact!==undefined&&r.contact!==null)checkContact(r,what);
 for(const [name,m] of Object.entries(r.masks??{})){if(bytesOf(m.nodes).length!==n)fail(`${what}'s mask ${name} has one byte per node, not ${bytesOf(m.nodes).length} for ${n}.`);
  if(m.triangles!==undefined&&!(typeof m.triangles==='string'&&bytesOf(m.triangles).length===r.mesh.triangle_count))fail(`${what}'s mask ${name} has one byte per triangle, or no triangles.`);}
 if(r.isolines!==undefined&&r.isolines!==null){
  if(!Array.isArray(r.isolines))fail(`${what}'s isolines are a list.`);
  for(const s of r.isolines){const f=isObject(s)?r.fields.find(x=>x.name===s.field):null;
   if(!f||f.where==='triangles'||!Number.isFinite(s.value)||typeof s.title!=='string'||!s.title)fail(`${what}'s isolines each name a field with a value at every node, a value (a number) and a title.`);}}
 for(const h of Array.isArray(r.history)?r.history:r.history?[r.history]:[])
  if(h?.x?.at!==undefined&&!(Array.isArray(h.x.at)&&h.x.at.length===instantsOf(r)&&h.x.at.every(Number.isFinite)))
   fail(`${what}'s history ${JSON.stringify(h.title??'')} marks ${Array.isArray(h.x.at)?h.x.at.length:'no'} instants, not ${instantsOf(r)}.`);
 // S18: a spectrum history gives one value or null per frequency in each series
 if(r.history?.form==='spectrum'){const h=r.history,n=Array.isArray(h.x?.values)?h.x.values.length:-1;
  if(n<1||!h.x.values.every(v=>Number.isFinite(v)&&v>0)||!Array.isArray(h.series)||!h.series.every(s=>typeof s.name==='string'&&Array.isArray(s.values)&&s.values.length===n&&s.values.every(v=>v===null||Number.isFinite(v))))
   fail(`${what}'s spectrum gives its frequencies (above 0) and, per series, a name and one number or null per frequency.`);
  if(h.series.some(s=>s.bands!==undefined&&!(Array.isArray(s.bands)&&s.bands.every(b=>isObject(b)&&[b.nominal,b.lower,b.upper].every(v=>Number.isFinite(v)&&v>0)&&(b.value===null||Number.isFinite(b.value))&&typeof b.note==='string'))))
   fail(`${what}'s bands each give a nominal frequency, two edges, a value or null, and a note.`);}
 // S16: a field's NaN values are no value there (per step: an acoustic phase where |p| is too small to have one)
 for(const f of r.fields)if(f.no_value_note!==undefined&&typeof f.no_value_note!=='string')fail(`${what}'s field ${f.name} gives the words of its no-value places as text.`);
 const given=k=>r[k]!==undefined&&r[k]!==null;
 if(given('time')&&given('sweep'))fail(`${what} has a time axis or a sweep, not both.`);
 if(given('path')&&(given('time')||given('sweep')))fail(`${what} has one axis: a time axis, a sweep or a load path, not two.`);
 // S15: a frequency axis {values (Hz above 0), unit, of?}, the only axis of its record
 if(given('frequency')&&(given('time')||given('sweep')||given('path')))fail(`${what} has one axis: a time axis, a sweep, a load path or a frequency, not two.`);
 if(given('frequency')){const f=r.frequency;
  if(!isObject(f)||!Array.isArray(f.values)||!f.values.length||!f.values.every(v=>Number.isFinite(v)&&v>0)||typeof f.unit!=='string')
   fail(`${what}'s frequency gives its frequencies (numbers above 0) and their unit.`);}
 if(given('path')){const p=r.path.points,finite=v=>Array.isArray(v)&&v.length===2&&v.every(Number.isFinite);
  if(!Array.isArray(p)||!p.length||!p.every(x=>isObject(x)&&Number.isInteger(x.index)&&x.index>=1&&Number.isFinite(x.load_factor)&&isObject(x.translations??{})&&Object.values(x.translations??{}).every(finite)))
   fail(`${what}'s load path gives its steps, each with its number (from 1), its load factor and its surfaces' translations (x, y).`);}
 if(r.sweep!==undefined&&r.sweep!==null){const p=r.sweep.points;
  if(!Array.isArray(p)||!p.length||!p.every(x=>isObject(x)&&Number.isInteger(x.index)&&isObject(x.voltages)&&Object.values(x.voltages).every(Number.isFinite)))
   fail(`${what}'s sweep gives its points, each with an index and its contacts' voltages.`);}
 if(given('time')||given('sweep')||given('path')||given('frequency')){
  const t=r.time?.values,k=r.sweep?r.sweep.points.length:r.path?r.path.points.length:r.frequency?r.frequency.values.length:Array.isArray(t)?t.length:0;
  if(!r.sweep&&!r.path&&!r.frequency&&(!k||!t.every(Number.isFinite)||typeof r.time.unit!=='string'))fail(`${what}'s time gives its instants (numbers) and their unit.`);
  const s=r.steps??{},count=(list,name,n=k)=>{if(list!==undefined&&(!Array.isArray(list)||list.length!==n))fail(`${what}'s ${name} has ${Array.isArray(list)?list.length:'no'} instants, not ${n}.`);};
  // steps.fields_at (optional): the instants that hold fields, in order; the fields, vector and deformation steps are
  // given at those only, every other step list at every instant. Without it every instant holds fields.
  const at=s.fields_at;
  if(at!==undefined&&!(Array.isArray(at)&&at.length>0&&at.every((x,i)=>Number.isInteger(x)&&x>=0&&x<k&&(i===0||x>at[i-1]))))
   fail(`${what}'s steps.fields_at lists the instants that hold fields: whole numbers from 0 to ${k-1}, increasing, at least one.`);
  const held=at?at.length:k;
  for(const [name,list] of Object.entries(s.fields??{})){count(list,`field ${name}`,held);if(!r.fields.some(f=>f.name===name))fail(`${what}'s steps name a field ${name} it does not have.`);}
  count(s.vector,'vector',held);count(s.deformation,'deformation',held);count(s.contact,'contact');count(s.boundary_rows,'boundary rows');count(s.values,'values');count(s.balance,'balance');
  for(const f of r.fields)if(f.of_vector!==undefined&&!['magnitude','x','y'].includes(f.of_vector))fail(`${what}'s field ${f.name} is of the vector's magnitude, x or y.`);
 }
 for(const t of r.tables??[])if(!Array.isArray(t.columns)||!t.rows.every(x=>x.values.length===t.columns.length&&x.values.every(Number.isFinite)))fail(`${what}'s table ${t.title} is not numbers under its columns.`);
 for(const [name,b64] of Object.entries(m.parts??{}))if(u32(b64).some(i=>i>=m.triangle_count))fail(`${what}'s mesh part ${name} names a triangle the mesh does not have.`);
 for(const f of r.fields){
  if(f.part!==undefined&&!(f.part in (m.parts??{})))fail(`${what}'s field ${f.name} is on ${f.part}, which is not a part of its mesh.`);
  if(f.group!==undefined&&!r.groups?.[f.group]?.available)fail(`${what}'s field ${f.name} belongs to no state of the record.`);}
 if(r.curve){const c=r.curve,n=c.x?.values?.length;
  if(!(n>0)||![c.x,c.y,...(c.columns??[])].every(v=>Array.isArray(v?.values)&&v.values.length===n&&v.values.every(Number.isFinite))||c.solid?.length!==n||!Array.isArray(c.marks))
   fail(`${what}'s curve is not as many numbers in every column.`);}
 ADAPTERS.get(r.adapter)?.checkRecord?.(r,what);
 return r;
}

const MESHES=new WeakMap();
/** The record's mesh, decoded once: coordinates, triangles, edges, boundary edges, a point locator. */
export function meshOf(record){
 if(MESHES.has(record.mesh))return MESHES.get(record.mesh);
 const m=record.mesh,xy=f64(m.nodes),tri=u32(m.triangles),n=m.node_count,nt=m.triangle_count;
 const edges=m.edges?u32(m.edges):new Uint32Array(0),edgeIndex=new Map();
 for(let i=0;i<edges.length/2;i++){const a=edges[2*i],b=edges[2*i+1];edgeIndex.set(a<b?a*n+b:b*n+a,i);}
 const boundary={};for(const [name,b64] of Object.entries(m.boundary||{}))boundary[name]=u32(b64);
 let xmin=Infinity,xmax=-Infinity,ymin=Infinity,ymax=-Infinity;
 for(let i=0;i<n;i++){const x=xy[2*i],y=xy[2*i+1];if(x<xmin)xmin=x;if(x>xmax)xmax=x;if(y<ymin)ymin=y;if(y>ymax)ymax=y;}
 const lengths=[];
 for(let t=0;t<nt;t++)for(const [i,j] of [[0,1],[1,2],[2,0]]){const a=tri[3*t+i],b=tri[3*t+j];if(a<b)lengths.push(Math.hypot(xy[2*a]-xy[2*b],xy[2*a+1]-xy[2*b+1]));}
 lengths.sort((a,b)=>a-b);
 const median=lengths.length?lengths[Math.floor(lengths.length/2)]:0;
 // a uniform grid of triangle buckets over the bounding box
 const g=Math.max(1,Math.ceil(Math.sqrt(nt/2))),cw=(xmax-xmin)/g||1,ch=(ymax-ymin)/g||1,cells=Array.from({length:g*g},()=>[]);
 const cell=(v,lo,w)=>Math.min(g-1,Math.max(0,Math.floor((v-lo)/w)));
 for(let t=0;t<nt;t++){
  let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
  for(let k=0;k<3;k++){const p=tri[3*t+k];x0=Math.min(x0,xy[2*p]);x1=Math.max(x1,xy[2*p]);y0=Math.min(y0,xy[2*p+1]);y1=Math.max(y1,xy[2*p+1]);}
  for(let i=cell(x0,xmin,cw);i<=cell(x1,xmin,cw);i++)for(let j=cell(y0,ymin,ch);j<=cell(y1,ymin,ch);j++)cells[j*g+i].push(t);
 }
 const segments=[];for(const pairs of Object.values(boundary))for(let i=0;i<pairs.length;i+=2)segments.push([pairs[i],pairs[i+1]]);
 const parts=Object.fromEntries(Object.entries(m.parts??{}).map(([name,b64])=>{const on=new Uint8Array(nt);for(const t of u32(b64))on[t]=1;return [name,on];}));
 const out={xy,tri,n,nt,edges,edgeIndex,boundary,segments,parts,domain:{xmin,xmax,ymin,ymax},median,grid:{g,cw,ch,cells,cell}};
 MESHES.set(record.mesh,out);return out;
}
/** Barycentric coordinates of p in triangle t. */
export function barycentric(mesh,t,p){
 const {xy,tri}=mesh,a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 const x1=xy[2*a],y1=xy[2*a+1],x2=xy[2*b],y2=xy[2*b+1],x3=xy[2*c],y3=xy[2*c+1];
 const det=(y2-y3)*(x1-x3)+(x3-x2)*(y1-y3);
 const l1=((y2-y3)*(p[0]-x3)+(x3-x2)*(p[1]-y3))/det,l2=((y3-y1)*(p[0]-x3)+(x1-x3)*(p[1]-y3))/det;
 return [l1,l2,1-l1-l2];
}
/** The triangle holding p ({t, lam}) or null: outside the mesh, a hole or a post. */
export function locate(mesh,p,tolerance=BARYCENTRIC_TOLERANCE){
 const {domain:d,grid:{g,cw,ch,cells,cell}}=mesh;
 if(!(p[0]>=d.xmin-tolerance&&p[0]<=d.xmax+tolerance&&p[1]>=d.ymin-tolerance&&p[1]<=d.ymax+tolerance))return null;
 for(const t of cells[cell(p[1],d.ymin,ch)*g+cell(p[0],d.xmin,cw)]){
  const lam=barycentric(mesh,t,p);if(lam[0]>=-tolerance&&lam[1]>=-tolerance&&lam[2]>=-tolerance)return {t,lam};
 }
 return null;
}

// -- masks: record.masks[name] = {nodes: one byte per node (1: no value there), triangles?: one byte per triangle, note};
// a field with `mask` has no value at those nodes (its array holds 0 there). A mask with `triangles` draws grey and
// probes as no value exactly the triangles it marks (a triangle can lack a value with all three vertices valued: a
// separator one element thick between two electrodes); a mask without them (every older record) marks a triangle
// with such a vertex, as before.
const MASKS=new WeakMap();
export function maskOf(record,name){
 const m=record.masks?.[name];if(!m)return null;
 if(!MASKS.has(m))MASKS.set(m,m.all?{nodes:new Uint8Array(record.mesh.node_count).fill(1),triangles:new Uint8Array(record.mesh.triangle_count).fill(1),note:m.note??''}:
  {nodes:bytesOf(m.nodes),triangles:m.triangles===undefined?null:bytesOf(m.triangles),note:m.note??''});
 return MASKS.get(m);
}
const maskedTriangle=(mask,tri,t)=>!!mask&&(mask.triangles?!!mask.triangles[t]:!!(mask.nodes[tri[3*t]]||mask.nodes[tri[3*t+1]]||mask.nodes[tri[3*t+2]]));
export const MASK_GREY=[0xd1,0xd5,0xdb];

// -- fields
export function fieldSpec(record,name){
 const f=record.fields.find(x=>x.name===name);
 if(!f)fail(`field: one of ${record.fields.map(x=>x.name).join(', ')}`);
 return f;
}
const VALUES=new WeakMap();
export function fieldValues(record,name){
 const f=fieldSpec(record,name);if(f.array)return f.array;if(!VALUES.has(f))VALUES.set(f,f32(f.values));return VALUES.get(f);
}
/** The drawing model of a field: its values, range, unit and title. A field whose range is at most FLAT_OF_SCALE of
 * the scale the record gives it (exactly zero in theory: Couette's u_y and pressure) is flat: drawn in one colour,
 * its colour bar reading zero, with a note giving the round-off's size. */
const RANGES=new WeakMap();
/** A field's range over every kept instant of a transient record (built once per record and field). */
export function rangeOverInstants(whole,name){
 let cache=RANGES.get(whole);if(!cache){cache=new Map();RANGES.set(whole,cache);}
 if(cache.has(name))return cache.get(name);
 let min=Infinity,max=-Infinity;
 const at=whole.steps?.fields_at;
 for(let k=0;k<instantsOf(whole);k++){if(at&&!at.includes(k))continue;const r=atInstant(whole,k);({min,max}=extent(r,name,min,max));}
 const out={min,max};cache.set(name,out);return out;
}
/** A field's least and largest value, the masked nodes left out (a log field: its positive values only). */
function extent(record,name,min=Infinity,max=-Infinity){
 const f=fieldSpec(record,name),v=fieldValues(record,name),mask=f.mask?maskOf(record,f.mask):null,log=f.colour==='log';
 for(let i=0;i<v.length;i++){if(mask&&f.where!=='triangles'&&mask.nodes[i])continue;const x=v[i];if(x!==x)continue;if(log&&!(x>0))continue;if(x<min)min=x;if(x>max)max=x;}
 return {min,max};
}
/** The drawing model of a field. At an instant of a transient record the colour range is, by default, one range over
 * every kept instant (range 'all'), or the instant's own (range 'instant'); `range` and `rangeNote` say which. A record
 * without time has its own range only (its model is as it always was). */
/** A field's own colour range [lo, hi] (`range`, lo < hi, both finite), or null: the map then spans it at every
 * instant, whatever the values shown. */
/** A unit as the notes write it after a number: none for a dimensionless field ("1" or none). */
const noteUnit=u=>u&&u!=='1'?u:'';
const fixedRange=f=>Array.isArray(f.range)&&f.range.length===2&&f.range.every(Number.isFinite)&&f.range[0]<f.range[1]?f.range:null;
export function fieldModel(record,name,{range='all'}={}){
 const f=fieldSpec(record,name),values=fieldValues(record,name);
 let min=Infinity,max=-Infinity;
 if(record.whole&&range==='all')({min,max}=rangeOverInstants(record.whole,name));
 else if(f.mask||f.colour==='log'||f.no_value_note!==undefined)({min,max}=extent(record,name));
 else for(const v of values){if(v<min)min=v;if(v>max)max=v;}   // a node without a value holds NaN
 if(!fixedRange(f)&&f.labels)[min,max]=[0,f.labels.length-1];   // a field of labels (the regions): its ends
 // flat: a range of at most FLAT_OF_SCALE of the scale; zero when its size is that small too (a flow's u_y), else
 // uniform at its value (a doping that is the same everywhere): drawn in one colour either way
 const fixed=fixedRange(f);if(fixed)[min,max]=fixed;   // a field's own colour range (a fraction: 0 to 1)
 const flat=!fixed&&Number.isFinite(min)&&Number.isFinite(f.scale)&&f.scale>=0&&max-min<=FLAT_OF_SCALE*f.scale;   // no value at all: not flat
 const size=Math.max(Math.abs(min),Math.abs(max)),zero=flat&&size<=FLAT_OF_SCALE*f.scale;
 const out={name,title:f.title,unit:f.unit,where:f.where,values,min,max,note:f.note??'',flat,zero,ramp:f.ramp??null,labels:f.labels??null,part:f.part??null,
  ...(f.absent?{absent:true,absentNote:f.absent_note??words('last_step_only',{field:f.title})}:{}),
  flatNote:!flat?'':zero?words(f.part?'flat_part':'flat_field',{field:f.title,size:sig(size,2),unit:f.unit}):words('uniform_field',{field:f.title,value:sig(max),unit:f.unit})};
 if(fixed){out.range='fixed';out.rangeNote=words('range_note_fixed',{min:sig(min),max:sig(max),unit:noteUnit(f.unit)}).trim();}
 else if(record.whole){out.range=range==='all'?'all':'instant';const axis=axisOf(record.whole);
  out.rangeNote=words(out.range==='all'?{sweep:'range_note_all_points',path:'range_note_all_steps',frequency:'range_note_all_frequencies'}[axis]??'range_note_all':{sweep:'range_note_point',path:'range_note_step',frequency:'range_note_frequency'}[axis]??'range_note_instant',{n:instantsOf(record.whole),min:sig(min),max:sig(max),unit:noteUnit(f.unit)}).trim();}
 if(f.no_value_note!==undefined&&values.some(x=>x!==x))out.noValueNote=f.no_value_note;   // S16: grey where NaN
 if(f.colour==='log'){out.log=true;out.floor=f.floor;out.logNote=words('log_note',{floor:sig(f.floor),unit:f.unit});}
 if(f.mask){const m=maskOf(record,f.mask);out.mask=m;out.maskNote=m?.note??'';}
 return out;
}
/** S17: a P2 field at barycentric lam in triangle t, linear on the sub-triangle of the four (cut at the edge
 * midpoints) that holds it, so it is exact at the six nodes; mids are the triangle's midpoint values' indices
 * (edges a–b, b–c, c–a). */
export function p2Mids(mesh,t){
 const {tri,n,edgeIndex}=mesh,a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2],mid=(i,j)=>n+edgeIndex.get(i<j?i*n+j:j*n+i);
 return [mid(a,b),mid(b,c),mid(c,a)];
}
export function p2Value(v,tri,t,mids,[l1,l2,l3]){
 const va=v[tri[3*t]],vb=v[tri[3*t+1]],vc=v[tri[3*t+2]],ab=v[mids[0]],bc=v[mids[1]],ca=v[mids[2]];
 if(l1>=0.5)return va*(2*l1-1)+ab*(2*l2)+ca*(2*l3);
 if(l2>=0.5)return vb*(2*l2-1)+ab*(2*l1)+bc*(2*l3);
 if(l3>=0.5)return vc*(2*l3-1)+bc*(2*l2)+ca*(2*l1);
 return ab*(1-2*l3)+bc*(1-2*l1)+ca*(1-2*l2);
}
/** A field's value at p: linear in a triangle for a nodal field, the triangle's value otherwise; null outside. */
export function fieldAt(record,name,p,hit=null){
 const mesh=meshOf(record),h=hit??locate(mesh,p);if(!h)return null;
 const f=fieldSpec(record,name),v=fieldValues(record,name);
 if(f.mask&&maskedTriangle(maskOf(record,f.mask),mesh.tri,h.t))return NaN;   // no value there (the probe says so)
 if(f.part&&!mesh.parts[f.part][h.t])return null;
 if(f.where==='triangles')return v[h.t];
 if(f.interpolation==='p2')return p2Value(v,mesh.tri,h.t,p2Mids(mesh,h.t),h.lam);
 const {tri}=mesh;return h.lam[0]*v[tri[3*h.t]]+h.lam[1]*v[tri[3*h.t+1]]+h.lam[2]*v[tri[3*h.t+2]];
}
// -- the deformed shape (S10): a record's `deformation` {title, unit, values: x and y at each node} (a displacement at
// the nodes; per step in steps.deformation) draws the mesh's outline at x + s·u over the undeformed outline. A
// displacement is not a velocity: such a record has no vector field, so no arrows and no streamlines.
const DEFORMATIONS=new WeakMap();
export function deformationOf(record){
 const d=record?.deformation;if(!d)return null;
 if(!DEFORMATIONS.has(d))DEFORMATIONS.set(d,f32(d.values));return DEFORMATIONS.get(d);
}
export const DEFORMATION_SHARE=0.05;   // the starting scale draws the largest |u| at this share of the domain's size
/** The starting scale s: the largest |u| over every kept step drawn at 5% of the domain's size (1 when u is 0). */
export function deformationScale(record){
 const whole=record.whole??record,n=instantsOf(whole),d=meshOf(whole).domain;
 const size=Math.max(d.xmax-d.xmin,d.ymax-d.ymin);let big=0;
 for(const r of n?Array.from({length:n},(_,k)=>atInstant(whole,k)):[whole]){const u=deformationOf(r);if(!u)continue;
  for(let i=0;i<u.length;i+=2)big=Math.max(big,Math.hypot(u[i],u[i+1]));}
 return big>0?DEFORMATION_SHARE*size/big:1;
}
/** A node's position drawn at scale s: x + s·u. */
export function deformedAt(record,node,s){
 const {xy}=meshOf(record),u=deformationOf(record);
 return u?[xy[2*node]+s*u[2*node],xy[2*node+1]+s*u[2*node+1]]:[xy[2*node],xy[2*node+1]];
}
/** The outline: each boundary segment undeformed and at x + s·u, as [[a, b]...] pairs of points. */
export function outlineOf(record,s){
 const mesh=meshOf(record),{xy}=mesh;
 return {undeformed:mesh.segments.map(([i,j])=>[[xy[2*i],xy[2*i+1]],[xy[2*j],xy[2*j+1]]]),
  deformed:deformationOf(record)?mesh.segments.map(([i,j])=>[deformedAt(record,i,s),deformedAt(record,j,s)]):null};
}
/** The displacement at p (linear in its triangle), or null outside. */
export function deformationAt(record,p,hit=null){
 const u=deformationOf(record);if(!u)return null;
 const mesh=meshOf(record),h=hit??locate(mesh,p);if(!h)return null;
 const {tri}=mesh,[a,b,c]=[tri[3*h.t],tri[3*h.t+1],tri[3*h.t+2]];
 return [h.lam[0]*u[2*a]+h.lam[1]*u[2*b]+h.lam[2]*u[2*c],h.lam[0]*u[2*a+1]+h.lam[1]*u[2*b+1]+h.lam[2]*u[2*c+1]];
}
// -- contact surfaces (S11, S12): record.contact {pairs: [{name, friction, nodes (the slave nodes in surface order,
// chain after chain), chains (each chain's node count), values: {pressure, gap, tangential (with friction), state,
// paired}}]} (per step in steps.contact: each pair's values). state: 0 open; frictionless 1 in contact; with friction
// 1 stick, 2 slip. A node not paired with its master is unpaired, whatever its state.
const CONTACT_KEYS=['pressure','gap','state','paired'];
function checkContact(r,what){
 const c=r.contact,n=r.mesh.node_count;
 if(!Array.isArray(c.pairs))fail(`${what}'s contact gives its pairs.`);
 for(const p of c.pairs){
  const nodes=u32(p.nodes),total=Array.isArray(p.chains)?p.chains.reduce((a,b)=>a+b,0):-1;
  if(!(typeof p.name==='string')||total!==nodes.length||!p.chains.every(x=>Number.isInteger(x)&&x>0))fail(`${what}'s contact pair ${p.name} gives its nodes and its chains' node counts, which add up to them.`);
  if(nodes.some(v=>v>=n))fail(`${what}'s contact pair ${p.name} names a node the mesh does not have.`);
  for(const key of [...CONTACT_KEYS,...(p.friction?['tangential']:[])]){
   const v=p.values?.[key],len=v===undefined?-1:(key==='state'||key==='paired'?bytesOf(v).length:f64(v).length);
   if(len!==nodes.length)fail(`${what}'s contact pair ${p.name} gives ${key} at each of its ${nodes.length} nodes.`);}
  const state=bytesOf(p.values.state),paired=bytesOf(p.values.paired),top=p.friction?2:1;
  if(state.some(v=>v>top))fail(`${what}'s contact pair ${p.name} gives each node's state as 0 (open) or ${p.friction?'1 (stick) or 2 (slip)':'1 (in contact)'}.`);
  if(paired.some(v=>v>1))fail(`${what}'s contact pair ${p.name} gives each node as paired (1) or not (0).`);
 }
}
const CONTACTS=new WeakMap();
function pairValues(p){
 if(!CONTACTS.has(p.values)){const v=p.values;
  CONTACTS.set(p.values,{pressure:f64(v.pressure),gap:f64(v.gap),tangential:v.tangential?f64(v.tangential):null,state:bytesOf(v.state),paired:bytesOf(v.paired)});}
 return CONTACTS.get(p.values);
}
/** A slave node's mark (S12): 'unpaired' (a cross), 'open' (a hollow circle), 'contact' (frictionless, a filled
 * circle), 'stick' (a filled square) or 'slip' (a filled triangle). */
export const markOf=(friction,state,paired)=>!paired?'unpaired':state===0?'open':!friction?'contact':state===1?'stick':state===2?'slip':fail(`A contact state is 0, 1 or 2, not ${state}.`);
export const MARK_SHAPES=Object.freeze({open:'hollow circle',contact:'filled circle',stick:'filled square',slip:'filled triangle',unpaired:'cross'});
/** The profile of one pair at the shown step (S11): per chain, its nodes in surface order with the arc length s from
 * the chain's first node (m, along the undeformed surface), the pressure, the gap, with friction the tangential
 * traction, and each node's mark; the counts of each mark; the largest pressure (the pair's own numbers). */
export function profileOf(record,name){
 const p=record.contact?.pairs?.find(x=>x.name===name)??fail(`No contact pair ${JSON.stringify(name)}.`);
 const {xy}=meshOf(record),nodes=u32(p.nodes),v=pairValues(p),chains=[];let at=0,max=0;
 const counts={open:0,contact:0,stick:0,slip:0,unpaired:0};
 for(const length of p.chains){
  const points=[];let s=0;
  for(let i=at;i<at+length;i++){
   const node=nodes[i];if(i>at){const a=nodes[i-1];s+=Math.hypot(xy[2*node]-xy[2*a],xy[2*node+1]-xy[2*a+1]);}
   const mark=markOf(!!p.friction,v.state[i],v.paired[i]);counts[mark]++;
   if(v.pressure[i]>max)max=v.pressure[i];
   points.push({node,s,pressure:v.pressure[i],gap:v.gap[i],...(v.tangential?{traction:v.tangential[i]}:{}),mark});
  }
  chains.push({points});at+=length;
 }
 return {name,friction:!!p.friction,chains,counts,maxPressure:max};
}
/** The legend of a pair's marks at the shown step: "top: open 3, stick 5, slip 2, unpaired 1". */
export function marksLegend(record,name){
 const {counts,friction}=profileOf(record,name);
 const keys=['open',...(friction?['stick','slip']:['contact']),'unpaired'];
 return words('marks_legend',{pair:name,counts:keys.map(k=>`${W[`mark_${k}`]} ${counts[k]}`).join(', ')});
}
/** Every slave node's mark on the map (S12), at its drawn position x + s·u. */
export function marksOf(record,s){
 const out=[];for(const p of record.contact?.pairs??[]){const nodes=u32(p.nodes),v=pairValues(p);
  for(let i=0;i<nodes.length;i++)out.push({pair:p.name,node:nodes[i],at:deformedAt(record,nodes[i],s),mark:markOf(!!p.friction,v.state[i],v.paired[i])});}
 return out;
}
export function requireVector(record){
 if(!record.vector)fail(words('no_vector',{fields:record.fields.map(f=>f.name).join(', ')}));
 return record.vector;
}
const VECTORS=new WeakMap();
const vectorValues=record=>{const v=requireVector(record);if(v.array)return v.array;if(!VECTORS.has(v))VECTORS.set(v,f32(v.values));return VECTORS.get(v);};   // an array: a computed vector (two runs' difference)
/** The vector field at p (P2: vertex and edge-midpoint values; P0: its triangle's value, as a Darcy velocity is
 * given; else linear), or null outside. */
export function vectorAt(record,p,hit=null){
 const spec=requireVector(record),mesh=meshOf(record),h=hit??locate(mesh,p);if(!h)return null;
 const v=vectorValues(record),{tri,n,edgeIndex}=mesh,[l1,l2,l3]=h.lam,t=h.t;
 const a=tri[3*t],b=tri[3*t+1],c=tri[3*t+2];
 let ux,uy;
 if(spec.interpolation==='p0'){ux=v[2*t];uy=v[2*t+1];}
 else if(spec.interpolation==='p2'){
  const mid=(i,j)=>n+edgeIndex.get(i<j?i*n+j:j*n+i);
  const dofs=[a,b,c,mid(a,b),mid(b,c),mid(c,a)],w=[l1*(2*l1-1),l2*(2*l2-1),l3*(2*l3-1),4*l1*l2,4*l2*l3,4*l3*l1];
  ux=0;uy=0;for(let k=0;k<6;k++){ux+=w[k]*v[2*dofs[k]];uy+=w[k]*v[2*dofs[k]+1];}
 }else{ux=l1*v[2*a]+l2*v[2*b]+l3*v[2*c];uy=l1*v[2*a+1]+l2*v[2*b+1]+l3*v[2*c+1];}
 return [ux,uy];
}

// -- time: a transient run's record gives `time` {values, unit} and `steps`, one entry per instant: steps.fields[name]
// (base64 as the field's values), steps.vector, steps.boundary_rows and steps.values. Its top-level fields, vector,
// boundary rows and values are the last instant's, so a reader without time shows the run's end. A field with
// `of_vector` ('magnitude', 'x' or 'y') is computed from the vector at the instant and stores no steps.
export const instantsOf=record=>Array.isArray(record?.sweep?.points)?record.sweep.points.length:Array.isArray(record?.path?.points)?record.path.points.length:Array.isArray(record?.frequency?.values)?record.frequency.values.length:Array.isArray(record?.time?.values)?record.time.values.length:0;
/** The record's axis: 'sweep', 'path' (a load path, S13), 'frequency' (S15), 'time', or null for a record of one state. */
export const axisOf=record=>record?.sweep?'sweep':record?.path?'path':record?.frequency?'frequency':Array.isArray(record?.time?.values)?'time':null;
const INSTANTS=new WeakMap();
function ofVector(vector,which){
 const v=f32(vector.values),m=v.length/2,out=new Float32Array(m);
 for(let i=0;i<m;i++)out[i]=which==='x'?v[2*i]:which==='y'?v[2*i+1]:Math.hypot(v[2*i],v[2*i+1]);
 return out;
}
/** The record as it was at instant k (0 the first time): its fields, vector, boundary rows and values then; a record
 * without time is itself. Each instant is built once per record. */
export function atInstant(record,k){
 const n=instantsOf(record);if(!n)return record;
 if(!Number.isInteger(k)||k<0||k>=n)fail(`An instant is a whole number from 0 to ${n-1}.`);
 let cache=INSTANTS.get(record);if(!cache){cache=new Map();INSTANTS.set(record,cache);}
 if(cache.has(k))return cache.get(k);
 const s=record.steps??{};
 // steps.fields_at: at an instant without fields the map is empty (no paint, no probe value, no arrows, no
 // deformation); its rows, values and balance are still the instant's own
 const at=s.fields_at,j=at?at.indexOf(k):k;
 if(j<0){const note=words(`fields_not_kept_${axisOf(record)}`);
  const fields=record.fields.map(f=>({...f,absent:true,absent_note:note}));
  const boundary=record.boundary&&s.boundary_rows?{...record.boundary,rows:s.boundary_rows[k]}:record.boundary;
  const contact=record.contact&&s.contact?{...record.contact,pairs:record.contact.pairs.map((p,i)=>({...p,values:s.contact[k][i]}))}:record.contact;
  const out={...record,fields,vector:null,boundary,values:s.values?s.values[k]:record.values,instant:k,fieldsKept:false,...(contact?{contact}:{})};
  delete out.deformation;if(s.balance)out.balance=s.balance[k];
  Object.defineProperty(out,'whole',{value:record,enumerable:false});cache.set(k,out);return out;}
 const vector=record.vector&&s.vector?{...record.vector,values:s.vector[j]}:record.vector;
 // a field may have no value at some instants (no_value_at: a transient potential's start at t = 0): it is drawn grey
 // and probed as no value there, through a mask over everything, and left out of the range over instants
 const none={},fields=record.fields.map(f=>{const g=f.of_vector&&vector&&s.vector?{...f,values:undefined,array:ofVector(vector,f.of_vector)}:
  s.fields?.[f.name]?{...f,values:s.fields[f.name][j]}:f.last_step_only&&k<n-1?{...f,absent:true}:f;   // S14: given at the last step only
  if(!f.no_value_at?.includes(k))return g;const name=`no_value:${f.name}`;none[name]={all:true,note:f.no_value_note??''};return {...g,mask:name};});
 const boundary=record.boundary&&s.boundary_rows?{...record.boundary,rows:s.boundary_rows[k]}:record.boundary;
 const contact=record.contact&&s.contact?{...record.contact,pairs:record.contact.pairs.map((p,i)=>({...p,values:s.contact[k][i]}))}:record.contact;
 const deformation=record.deformation&&s.deformation?{...record.deformation,values:s.deformation[j]}:record.deformation;
 const out={...record,fields,vector,boundary,values:s.values?s.values[k]:record.values,instant:k,...(deformation?{deformation}:{}),...(contact?{contact}:{}),
  ...(Object.keys(none).length?{masks:{...record.masks,...none}}:{})};
 if(s.balance)out.balance=s.balance[k];
 Object.defineProperty(out,'whole',{value:record,enumerable:false});   // the whole run, for its range over instants
 cache.set(k,out);return out;
}
/** The words of instant k: "t = … unit (instant k+1 of n)". */
/** "fields kept at N of M instants …" when a transient record kept fewer instants than its run has (time.of); else ''. */
export const keptText=record=>{const at=record?.steps?.fields_at;
 if(Array.isArray(at)&&at.length<instantsOf(record))return words(`fields_at_${axisOf(record)}`,{n:at.length,m:instantsOf(record)});
 const n=instantsOf(record),m=(record?.sweep??record?.path??record?.frequency??record?.time)?.of;return n&&Number.isInteger(m)&&m>n?words(record.sweep?'kept_points':record.path?'kept_steps':record.frequency?'kept_frequencies':'kept_instants',{n,m}):'';};
/** The words of a load path's step (S13): "step k of K: load factor f; top moved (x, y) mm" (k the run's own step
 * number, K its steps; a translation in m shown in mm). */
export function pathText(record,k){
 const p=record.path.points[k],m=record.path.of??record.path.points.length;
 const moved=Object.entries(p.translations??{}).map(([pair,[x,y]])=>words('path_moved',{pair,x:sig(x*1e3),y:sig(y*1e3)}));
 return [words('path_label',{k:p.index,m,f:sig(p.load_factor)}),...moved].join('; ');
}
/** The words of a frequency (S15): "f = 500 Hz (frequency 2 of 4)". */
export const frequencyText=(record,k)=>words('frequency_label',{f:sig(record.frequency.values[k]),unit:record.frequency.unit,k:k+1,n:instantsOf(record)});
/** The words of a sweep's point: "equilibrium (every contact at 0 V)" or "bias point k of m: anode 0.4 V, cathode 0 V"
 * (k the run's own point number, m its bias points). */
export function pointText(record,k){
 const p=record.sweep.points[k];if(p.index===0)return W.sweep_equilibrium;
 const voltages=Object.entries(p.voltages).map(([c,v])=>`${c} ${sig(v)} V`).join(', ');
 return words('sweep_label',{k:p.index,m:(record.sweep.of??record.sweep.points.length)-1,voltages});
}
/** The seed and clear words of the streamline controls: the adapter's label of its lines (flow in time: instantaneous
 * streamlines) when it gives one for the document, else the shell's own words. */
export function streamlineWords(adapter,doc){
 const label=typeof adapter?.streamlineLabel==='function'?adapter.streamlineLabel(doc):null;
 return label?{seed:words('click_seed_label',{label}),clear:words('clear_label',{label})}:{seed:W.click_seed,clear:W.clear_streamlines};
}
/** The words of a running run's progress (its status's `progress` and `elapsed_seconds`): the time reached of the
 * end time, the steps accepted and rejected, the seconds so far; '' when the status has none. */
export function progressText(status){
 const p=status?.progress;if(!p||!Number.isFinite(p.time))return '';
 const vars={t:sig(p.time,3),end:sig(p.end_time,3),accepted:p.accepted_steps??0,rejected:p.rejected_steps??0,seconds:sig(status.elapsed_seconds??0,2)};
 return words(Number.isFinite(p.end_time)?'progress':'progress_open',vars);
}
/** The shown instant k's place on the record's axis, {value, unit}: a run in time its t, a load path its load factor
 * (unit "1"), a frequency axis its frequency; null for a bias sweep (its history marks the point itself) or no axis.
 * The history's marker and its "from the shown instant" range use it. */
export function axisAt(record,k){
 if(!Number.isInteger(k)||k<0)return null;
 if(Array.isArray(record?.time?.values))return k<record.time.values.length?{value:record.time.values[k],unit:record.time.unit}:null;
 if(Array.isArray(record?.path?.points))return k<record.path.points.length?{value:record.path.points[k].load_factor,unit:'1'}:null;
 if(Array.isArray(record?.frequency?.values))return k<record.frequency.values.length?{value:record.frequency.values[k],unit:record.frequency.unit}:null;
 return null;
}
export const instantText=(record,k)=>record.sweep?pointText(record,k):record.path?pathText(record,k):record.frequency?frequencyText(record,k):words('time_label',{t:sig(record.time.values[k]),unit:record.time.unit,k:k+1,n:instantsOf(record)});
/** A sweep that stopped (a refusal's `stopped`: the failed point's number and voltages, the last converged point's,
 * the bias points, the contact that moved most and whether it is a gate): what failed, the last converged voltages and
 * one next step, in the sweep's direction (a sweep towards negative voltages ends at or above the last converged one). */
export function nextStep(st){
 const c=st.contact,from=st.last?.[c],to=st.failed?.[c];
 return words(to<from?'stopped_next_down':'stopped_next_up',{contact:c,last:sig(from)});
}
export function stoppedLines(st){
 const v=o=>Object.entries(o??{}).map(([c,x])=>`${c} ${sig(x)} V`).join(', ');
 const point=(k,o)=>k===0?W.sweep_equilibrium:words('sweep_label',{k,m:st.points,voltages:v(o)});
 return [words('stopped_failed',{point:words('sweep_label',{k:st.failed_index,m:st.points,voltages:''}).replace(/:\s*$/,''),voltages:v(st.failed)}),
  words('stopped_last',{last:point(st.last_index,st.last)}),nextStep(st)];
}

// -- the view: world to screen and back, the aspect kept, zoom about a centre
export function makeTransform(domain,width,height,{zoom=1,center=null,margin=12}={}){
 const w=Math.max(domain.xmax-domain.xmin,1e-300),h=Math.max(domain.ymax-domain.ymin,1e-300);
 const scale=Math.min((width-2*margin)/w,(height-2*margin)/h)*zoom;
 const c=center??[(domain.xmin+domain.xmax)/2,(domain.ymin+domain.ymax)/2];
 return {scale,center:c,width,height,zoom,
  toScreen:p=>[width/2+(p[0]-c[0])*scale,height/2-(p[1]-c[1])*scale],
  toWorld:s=>[c[0]+(s[0]-width/2)/scale,c[1]-(s[1]-height/2)/scale]};
}

// -- segment tests for walls and posts
function crosses(p,q,a,b){
 const d=(u,v,w)=>(v[0]-u[0])*(w[1]-u[1])-(v[1]-u[1])*(w[0]-u[0]);
 const d1=d(a,b,p),d2=d(a,b,q),d3=d(p,q,a),d4=d(p,q,b);
 return ((d1>0&&d2<0)||(d1<0&&d2>0))&&((d3>0&&d4<0)||(d3<0&&d4>0));
}
/** Whether the segment p→q crosses a boundary edge of the record's mesh. */
export function crossesBoundary(mesh,p,q){
 const {xy,segments}=mesh,x0=Math.min(p[0],q[0]),x1=Math.max(p[0],q[0]),y0=Math.min(p[1],q[1]),y1=Math.max(p[1],q[1]);
 for(const [i,j] of segments){
  const a=[xy[2*i],xy[2*i+1]],b=[xy[2*j],xy[2*j+1]];
  if(Math.max(a[0],b[0])<x0||Math.min(a[0],b[0])>x1||Math.max(a[1],b[1])<y0||Math.min(a[1],b[1])>y1)continue;
  if(crosses(p,q,a,b))return true;
 }
 return false;
}

/** Arrows on a screen grid (spacing in pixels, the same at every zoom): bases in the fluid, the longest equal
 * to the spacing and the others in proportion to |u(base)|; an arrow whose tip leaves the mesh or that crosses a
 * boundary edge is dropped, and the lengths are rescaled to the arrows kept (S2, S3). */
export function arrowsOf(record,transform,spacing=ARROW_SPACING_PX){
 requireVector(record);
 const mesh=meshOf(record),bases=[];
 for(let sy=spacing/2;sy<transform.height;sy+=spacing)for(let sx=spacing/2;sx<transform.width;sx+=spacing){
  const p=transform.toWorld([sx,sy]),hit=locate(mesh,p);if(!hit)continue;
  const u=vectorAt(record,p,hit),speed=Math.hypot(u[0],u[1]);if(!(speed>0))continue;
  bases.push({screen:[sx,sy],world:p,u,speed});
 }
 let kept=bases,arrows=[];
 for(let round=0;round<16;round++){
  const max=kept.reduce((m,b)=>Math.max(m,b.speed),0);if(!(max>0))return [];
  const next=[];arrows=[];
  for(const b of kept){
   const length=spacing*b.speed/max,dx=b.u[0]/b.speed*length,dy=-b.u[1]/b.speed*length;
   const tipScreen=[b.screen[0]+dx,b.screen[1]+dy],tip=transform.toWorld(tipScreen);
   if(!locate(mesh,tip)||crossesBoundary(mesh,b.world,tip))continue;
   next.push(b);arrows.push({base:b.screen,tip:tipScreen,length,speed:b.speed,world:b.world,tipWorld:tip});
  }
  if(next.length===kept.length)return arrows;
  kept=next;
 }
 return arrows;
}

/** A streamline from a seed: RK4 on the vector field with a step of STEP_OF_EDGE × the median edge length (the
 * time step h/|u| at each step's start), stopping where a stage point leaves the mesh or a step crosses a
 * boundary edge (a wall or a post), after maxSteps steps or maxLength, or where the velocity vanishes. */
export function streamline(record,seed,{maxSteps=MAX_STREAMLINE_STEPS,maxLength=Infinity,step=null,closeAfter=null}={}){
 requireVector(record);
 const mesh=meshOf(record),h=step??STEP_OF_EDGE*mesh.median;
 const at=p=>vectorAt(record,p);
 const start=at(seed);if(!start)return {points:[seed],stopped:'wall',steps:0,length:0};
 let peak=Math.hypot(start[0],start[1]);
 const points=[[seed[0],seed[1]]];let p=[seed[0],seed[1]],length=0,stopped='steps';
 for(let k=0;k<maxSteps;k++){
  const k1=at(p);if(!k1){stopped='wall';break;}
  const s=Math.hypot(k1[0],k1[1]);peak=Math.max(peak,s);
  if(!(s>1e-12*peak)){stopped='stagnation';break;}
  const dt=h/s;
  const p2=[p[0]+dt/2*k1[0],p[1]+dt/2*k1[1]],k2=at(p2);if(!k2){stopped='wall';break;}
  const p3=[p[0]+dt/2*k2[0],p[1]+dt/2*k2[1]],k3=at(p3);if(!k3){stopped='wall';break;}
  const p4=[p[0]+dt*k3[0],p[1]+dt*k3[1]],k4=at(p4);if(!k4){stopped='wall';break;}
  const q=[p[0]+dt/6*(k1[0]+2*k2[0]+2*k3[0]+k4[0]),p[1]+dt/6*(k1[1]+2*k2[1]+2*k3[1]+k4[1])];
  if(!locate(mesh,q)||crossesBoundary(mesh,p,q)){stopped='wall';break;}
  length+=Math.hypot(q[0]-p[0],q[1]-p[1]);points.push(q);p=q;
  if(length>=maxLength){stopped='length';break;}
  if(closeAfter!==null&&k>8&&Math.hypot(q[0]-seed[0],q[1]-seed[1])<closeAfter*h){stopped='closed';break;}
 }
 return {points,stopped,steps:points.length-1,length,step:h};
}

/** The probe at p: the shown field and, when the record has one, the vector. */
export function probeAt(record,field,p){
 const mesh=meshOf(record),hit=locate(mesh,p);if(!hit)return null;
 const f=fieldSpec(record,field),out={field:f.title,unit:f.unit,value:fieldAt(record,field,p,hit),at:p};
 if(f.labels)out.label=f.labels[out.value];
 if(record.vector)out.vector=vectorAt(record,p,hit);
 return out;
}
export function probeText(record,field,p){
 const r=probeAt(record,field,p);if(!r)return W.outside;
 if(fieldSpec(record,field).absent){const c=record.mesh.coordinates||['x','y'];
  return `${fieldSpec(record,field).absent_note??words('last_step_only',{field:r.field})} (${words('probe_at',{x:c[0],xv:sig(p[0],4),y:c[1],yv:sig(p[1],4)})})`;}
 if(r.value===null)return words('no_value',{field:r.field});
 if(Number.isNaN(r.value)){const f=fieldSpec(record,field),c=record.mesh.coordinates||['x','y'];
  return `${r.field}: ${words('masked',{note:maskOf(record,f.mask)?.note??f.no_value_note??''})} at ${c[0]} = ${sig(p[0],4)} m, ${c[1]} = ${sig(p[1],4)} m`;}
 const d=deformationAt(record,p),du=d?`; ${words('deformation_probe',{title:record.deformation.title,x:sig(d[0]),y:sig(d[1]),unit:record.deformation.unit})}`:'';
 const v=(r.vector?`; ${record.vector.title} = (${sig(r.vector[0])}, ${sig(r.vector[1])}) ${record.vector.unit}`:'')+du;
 const c=record.mesh.coordinates||['x','y'];
 return `${r.field} = ${r.label??`${sig(r.value)}${r.unit?` ${r.unit}`:''}`}${v} at ${c[0]} = ${sig(p[0],4)} m, ${c[1]} = ${sig(p[1],4)} m`;
}

// -- the tables
export const shown=(v,n=6)=>v===null||v===undefined?'—':typeof v==='number'?String(sig(v,n)):String(v);
/** The boundary table: the adapter's columns and one row per boundary name, the numbers to 6 digits (F2). */
const unitText=u=>String(u??'').replace('^2','²').replace('^3','³');
/** A cell: the number to 6 digits; a string as it is; a column with `below` (a row flag) and `scale` (a row key) shows
 * "below rounding (scale …)" where the row's flag is true, not the number (the record keeps the number). */
function cellText(r,c){
 if(c.below&&r[c.below]===true)return words('below_rounding',{scale:shown(r[c.scale],3),unit:unitText(c.unit)});
 return shown(r[c.key]);
}
/** The boundary table: the adapter's columns and one row per boundary name, the numbers to 6 digits (F2). A row may
 * give `warnings` ([{code, message}]) and a column's flag (`below`) marks the row: the table then has a notes column. */
export function boundaryTable(record){
 const b=record.boundary;if(!b)return null;
 const marks=b.rows.map(r=>[...(Array.isArray(r.warnings)?r.warnings.map(w=>`${w.code}: ${w.message}`):[]),
  ...(b.columns.some(c=>c.below&&r[c.below]===true)?[W.below_rounding_mark]:[])]);
 const notes=marks.some(m=>m.length);
 const out={head:['Boundary',...b.columns.map(c=>c.unit?`${c.title} (${unitText(c.unit)})`:c.title),...(notes?[W.row_notes]:[])],
  rows:b.rows.map((r,i)=>[r.name,...b.columns.map(c=>cellText(r,c)),...(notes?[marks[i].join('; ')]:[])]),depth:b.depth,note:b.note??''};
 if(notes)out.marks=marks;
 return out;
}
/** The balance line: the record's balance of flow (the sum of the outward flow rates, as the flow adapter gives it;
 * less a fluid source when the record gives one, against the source when no fluid comes in through a boundary) or of energy (balance.what 'energy': source + conductive in −
 * enthalpy out, with its relative size). */
export function balanceText(record){
 const b=record.balance;if(!b)return '';
 const unit=b.unit.replace('^2','²').replace('^3','³');
 if(b.what==='force'){const v=x=>Array.isArray(x)?`(${x.map(c=>shown(c)).join(', ')})`:shown(x);
  return words('balance_force',{applied:v(b.applied),reaction:v(b.reaction),imbalance:v(b.imbalance),unit});}
 if(b.what==='power')return words('balance_power',{input:shown(b.input),viscous:shown(b.viscous),thermal:shown(b.thermal),
  absorbed:shown(b.absorbed),porous:b.porous===null||b.porous===undefined?'':words('balance_power_porous',{porous:shown(b.porous)}),
  plates:b.plates===null||b.plates===undefined?'':words('balance_power_plates',{plates:shown(b.plates)}),unit,screens:b.screens===null||b.screens===undefined?'':words('balance_power_screens',{screens:shown(b.screens)}),ratio:shown(b.ratio,3)})
  +(Number.isFinite(b.bound)?words(b.ratio<=b.bound?'balance_power_ok':'balance_power_off',{bound:shown(b.bound,3)}):'');   // S19
 if(b.what==='charge')return words('balance_charge',{sum:shown(b.sum,3),unit,ratio:shown(b.ratio,3)});
 if(b.what==='current')return words('balance_current',{imbalance:shown(b.imbalance,3),bound:shown(b.bound,3),unit});
 if(b.what==='energy')return words('balance_energy',{source:shown(b.source),conductive:shown(b.conductive_in),
  enthalpy:shown(b.enthalpy_outflow),sum:shown(b.sum),unit,ratio:shown(b.ratio,3)});
 // fluid from inside only (review A9): the net against the source, as the record measures it
 if(b.source!==undefined&&b.source!==null&&b.ratio_of==='source')return words('balance_source_only',{sum:shown(b.sum),
  source:shown(b.source),net:shown(b.net),unit,ratio:shown(b.ratio,3)});
 if(b.source!==undefined&&b.source!==null&&b.ratio!==null&&b.ratio!==undefined)return words('balance_source',{sum:shown(b.sum),
  source:shown(b.source),net:shown(b.net),unit,ratio:shown(b.ratio,3),inflow:shown(b.largest_inflow)});
 return b.ratio===null||b.ratio===undefined?words('balance_none',{sum:shown(b.sum),unit})
  :words('balance_line',{sum:shown(b.sum),unit,ratio:shown(b.ratio,3),inflow:shown(b.largest_inflow)});
}
/** The record's warnings ({code, path, message} and the document's reason to accept one; an older record has none): [] when there are none. */
export const warningsOf=record=>Array.isArray(record?.warnings)?record.warnings.map(w=>({code:w.code,path:w.path||null,message:w.message,...(w.acknowledged===undefined?{}:{acknowledged:w.acknowledged})})):[];
// flow's own warnings are value rows too: shown once, in the list of warnings, when the record lists its warnings
export const valueRows=record=>(record.values||[]).filter(([label])=>!(label==='Warning'&&record.warnings)).map(([label,value,unit])=>[label,unit?`${shown(value)} ${unit}`:shown(value)]);
/** The history: [[step, value]...], logarithmic when the adapter says so; or, for a transient run, series against
 * time ({x: {values, unit}, series: [{name, values}]}): each series as [[t, value]...]. */
export function historyOf(record){
 const h=record.history;if(!h)return null;
 if(Array.isArray(h))return h.length?historyOf({history:h[0]}):null;   // S20: a list of histories, the first (historiesOf: all)
 if(h.form==='iv')return ivOf(h);
 if(h.form==='spectrum')return spectrumOf(h);
 if(Array.isArray(h.series))return {title:h.title,log:!!h.log,unit:h.unit??'',
  x:{unit:h.x.unit,...(typeof h.x.title==='string'?{title:h.x.title}:{}),...(Array.isArray(h.x.at)?{at:h.x.at}:{})},
  series:h.series.map(s=>({name:s.name,points:s.values.map((v,i)=>[h.x.values[i],v])}))};
 return {title:h.title,log:!!h.log,points:h.values.map((v,i)=>[i+(h.start??1),v])};
}
/** A table entry to 6 digits, with an exponent where it would be a row of zeros. */
const entryText=v=>v!==0&&(Math.abs(v)>=1e6||Math.abs(v)<1e-3)?v.toExponential(5):shown(v);
/** The record's tables: the head (its first cell names the rows) and the rows, the numbers to 6 digits. */
export const tablesOf=record=>(record.tables??[]).map(t=>({title:`${t.title} (${t.unit})`,head:[W.component,...t.columns],
 rows:t.rows.map(r=>[r.name,...r.values.map(entryText)]),note:t.note??''}));

/** S18: a history over frequency (history.form 'spectrum'): x the frequencies, one series per row with its own unit,
 * a null a gap; the x axis is logarithmic when the frequencies span more than one decade. */
export function spectrumOf(h){
 const x=h.x.values,lo=Math.min(...x),hi=Math.max(...x);
 return {form:'spectrum',title:h.title,x:{values:x,unit:h.x.unit,label:h.x.label??W.frequency,log:lo>0&&hi/lo>10},
  series:h.series.map(s=>({name:s.name,unit:s.unit??'',...(Array.isArray(s.bands)?{bands:s.bands}:{}),points:s.values.map((v,i)=>[x[i],v===null||v===undefined?null:v])}))};
}

/** Where a history marks the shown instant k: its own x of each kept instant (`x.at`: a load–displacement curve's
 * displacement at each kept step) when it gives one, else the instant's place on the record's axis; null for none. */
export function historyMarkAt(h,record,k){
 if(Array.isArray(h?.x?.at))return Number.isInteger(k)&&Number.isFinite(h.x.at[k])?h.x.at[k]:null;
 return axisAt(record,k)?.value??null;
}
/** Every history of the record (S20): a record's `history` is one history, or a list of them (series against time,
 * each with its own title and unit, drawn one under the other); [] when there is none. */
export function historiesOf(record){
 const h=record?.history;if(!h)return [];
 return (Array.isArray(h)?h:[h]).map(x=>historyOf({history:x})).filter(Boolean);
}
/** The current–voltage history (history.form 'iv'): per contact, its points [x, I, scale, below] at every point of
 * the run. The log axis's range comes from the points above their rounding scale only (|I| > scale and not flagged
 * below); a point at or below it is drawn grey at the bottom edge, at its x. A contact whose current is exactly 0 at
 * every point (a gate) is not drawn and the legend says so; when no point of any contact is above its scale, there
 * is no curve, only the sentence. */
// -- isolines (S21): record.isolines = [{field, value, title}]: the line where a node field equals the value (a melt
// front: the liquid fraction at 0.5), computed here from the field at the shown instant. Linear on each triangle: a
// vertex at or above the value is above it; an edge whose ends differ crosses at the interpolated point, so a
// triangle the line passes through gives one segment. A masked triangle gives none.
export const isolinesOf=record=>Array.isArray(record?.isolines)?record.isolines:[];
export function isolineSegments(record,field,level){
 const mesh=meshOf(record),f=fieldSpec(record,field),v=fieldValues(record,field),mask=f.mask?maskOf(record,f.mask):null;
 const {xy,tri,n,nt}=mesh,segments=[];let length=0,above=0,below=0;
 const up=new Uint8Array(n);for(let i=0;i<n;i++){up[i]=v[i]>=level?1:0;if(!mask?.nodes[i]){if(up[i])above++;else below++;}}
 for(let t=0;t<nt;t++){
  if(maskedTriangle(mask,tri,t))continue;
  const p=[tri[3*t],tri[3*t+1],tri[3*t+2]];
  if(up[p[0]]===up[p[1]]&&up[p[1]]===up[p[2]])continue;
  const ends=[];
  for(const [a,b] of [[0,1],[1,2],[2,0]])if(up[p[a]]!==up[p[b]]){const i=p[a],j=p[b],s=(level-v[i])/(v[j]-v[i]);
   ends.push([xy[2*i]+s*(xy[2*j]-xy[2*i]),xy[2*i+1]+s*(xy[2*j+1]-xy[2*i+1])]);}
  segments.push(ends);length+=Math.hypot(ends[1][0]-ends[0][0],ends[1][1]-ends[0][1]);
 }
 return {segments,length,above,below};
}
/** The words of an isoline: "melt front: f = 0.5" or, with no crossing, that the field is above (or below) the value
 * everywhere at this instant. */
export function isolineText(record,spec){
 const f=fieldSpec(record,spec.field),{segments,above}=isolineSegments(record,spec.field,spec.value),unit=f.unit?` ${f.unit}`:'';
 const args={name:spec.title,field:f.title??f.name,level:sig(spec.value),unit};
 return segments.length?words('isoline',args):words(above?'isoline_above':'isoline_below',args);
}
export function ivOf(h){
 const x=h.x.values,series=h.series.map(s=>({name:s.name,zero:s.values.every(v=>v===0),
  points:s.values.map((v,i)=>({x:x[i],i,current:v,scale:s.rounding[i],below:s.below[i]===true}))}));
 const above=series.filter(s=>!s.zero).flatMap(s=>s.points.filter(p=>!p.below&&Math.abs(p.current)>p.scale));
 const logs=above.map(p=>Math.log10(Math.abs(p.current)));
 const range=logs.length?{lo:Math.min(...logs),hi:Math.max(...logs)}:null;
 return {form:'iv',title:h.title,unit:h.unit,x:{unit:h.x.unit,label:h.x.label,values:x},series,range,
  none:!range,zeros:series.filter(s=>s.zero).map(s=>words('iv_zero',{name:s.name,unit:h.unit}))};
}

// -- states and the curve
/** The fields of a state, and those that belong to none. */
export const fieldsOf=(record,group)=>record.fields.filter(f=>f.group===undefined||f.group===group);
/** The field shown after another state is chosen: the same quantity there, else the state's first field. */
export function fieldInGroup(record,name,group){
 const f=fieldSpec(record,name);if(f.group===undefined)return name;
 const there=record.fields.filter(x=>x.group===group);
 return (there.find(x=>x.quantity===f.quantity)??there[0]??f).name;
}
export const CURVE=Object.freeze({width:560,height:320,left:58,right:14,top:12,bottom:34});
const niceStep=span=>{const p=10**Math.floor(Math.log10(span/4)),m=span/4/p;return (m<=1?1:m<=2?2:m<=5?5:10)*p;};
const ticksTo=top=>{const h=niceStep(top),out=[];for(let i=0;i*h<=top*(1+1e-9);i++)out.push(sig(i*h,12));return out;};
/** The curve on the drawing: the points, the segments between them (a line is solid from a solid point to the next one), the
 * marks and the ticks. A mark without an x sits on the voltage axis; one above the drawing is left out and counted. */
export function curveModel(record,box=CURVE){
 const c=record.curve;if(!c)return null;
 const xs=c.x.values,ys=c.y.values,xTop=Math.max(...xs)||1,yTop=(Math.max(...ys)||1)*1.05;
 const at=(x,y)=>[box.left+(box.width-box.left-box.right)*x/xTop,box.height-box.bottom-(box.height-box.top-box.bottom)*y/yTop];
 const points=xs.map((x,i)=>at(x,ys[i])),between=(v,a,b)=>v>Math.min(a,b)&&v<Math.max(a,b),segments=[];
 for(let i=0;i+1<xs.length;i++){                     // a requested state is a point of the curve too: the line goes through it
  const on=c.marks.filter(m=>m.kind==='requested'&&m.x!==null&&between(m.x,xs[i],xs[i+1])&&between(m.y,ys[i],ys[i+1])).sort((a,b)=>(a.x-b.x)*(xs[i+1]-xs[i]));
  const stops=[points[i],...on.map(m=>at(m.x,m.y)),points[i+1]];
  for(let k=0;k+1<stops.length;k++)segments.push({from:stops[k],to:stops[k+1],solid:c.solid[i],after:i});
 }
 const marks=c.marks.filter(m=>m.y<=yTop).map(m=>({...m,onCurve:m.x!==null,at:at(m.x??0,m.y)}));
 return {box,at,points,segments,marks,above:c.marks.length-marks.length,xTicks:ticksTo(xTop).map(v=>[v,at(v,0)]),yTicks:ticksTo(yTop).map(v=>[v,at(0,v)])};
}
/** The curve's point nearest to a place on the drawing. */
export function nearestPoint(model,[x,y]){
 let best=0,least=Infinity;model.points.forEach((p,i)=>{const d=Math.hypot(p[0]-x,p[1]-y);if(d<least){least=d;best=i;}});return best;
}
/** The curve as SVG, its text only numbers and units; `chosen` is the point being read. The words are the page's. */
export function curveSvg(record,chosen=null,box=CURVE){
 const m=curveModel(record,box);if(!m)return '';
 const f=v=>v.toFixed(2),line=(list,extra)=>list.length?`<path fill="none" stroke="#2f5f9e" stroke-width="2"${extra} d="${list.map(s=>`M${f(s.from[0])} ${f(s.from[1])}L${f(s.to[0])} ${f(s.to[1])}`).join('')}"/>`:'';
 const mark=k=>{const [x,y]=k.at,[a,b]=[f(x),f(y)];
  if(k.kind==='limit')return `<path data-mark="limit" fill="#a33a1d" d="M${a} ${f(y-7)}L${f(x+7)} ${b}L${a} ${f(y+7)}L${f(x-7)} ${b}Z"/>`;
  if(k.kind==='maximum')return `<circle data-mark="maximum" cx="${a}" cy="${b}" r="10" fill="none" stroke="#1f2937" stroke-width="1.5"/>`;
  return `<rect data-mark="${k.onCurve?'requested':'requested-off'}" x="${f(x-4)}" y="${f(y-4)}" width="8" height="8" stroke="#1f2937" fill="${k.onCurve?'#f5cc33':'#fff'}"/>`;};
 const x0=box.left,y0=box.height-box.bottom;
 return `<svg class="p2d-curve" viewBox="0 0 ${box.width} ${box.height}" aria-hidden="true">`+
  `<path fill="none" stroke="#8794a8" d="M${x0} ${box.top}L${x0} ${y0}L${box.width-box.right} ${y0}"/>`+
  m.xTicks.map(([v,[x]])=>`<path stroke="#8794a8" d="M${f(x)} ${y0}L${f(x)} ${y0+4}"/><text x="${f(x)}" y="${y0+16}" font-size="11" text-anchor="middle">${v}</text>`).join('')+
  m.yTicks.map(([v,[,y]])=>`<path stroke="#8794a8" d="M${x0-4} ${f(y)}L${x0} ${f(y)}"/><text x="${x0-7}" y="${f(y+4)}" font-size="11" text-anchor="end">${v}</text>`).join('')+
  line(m.segments.filter(s=>s.solid),' data-line="solid"')+line(m.segments.filter(s=>!s.solid),' data-line="dashed" stroke-dasharray="6 5"')+
  m.points.map(([x,y])=>`<circle cx="${f(x)}" cy="${f(y)}" r="2.5" fill="#2f5f9e"/>`).join('')+m.marks.map(mark).join('')+
  (chosen===null?'':`<circle data-chosen cx="${f(m.points[chosen][0])}" cy="${f(m.points[chosen][1])}" r="6" fill="none" stroke="#7a2e1f" stroke-width="2"/>`)+`</svg>`;
}
/** What the curve's point k reads. */
export function curveText(record,k){
 const c=record.curve,values=[c.y,c.x,...(c.columns??[])].map(v=>`${v.title} ${shown(v.values[k])}${v.unit?` ${v.unit}`:''}`).join(', ');
 return words('curve_point',{k:k+1,n:c.x.values.length,values,state:c.solid[k]?W.curve_stable:W.curve_unstable});
}

// -- colour: five stops, as the other 2D pages
const STOPS=[[0x30,0x54,0xbf],[0x21,0xa8,0xd6],[0x4d,0xba,0x5c],[0xf5,0xcc,0x33],[0xd6,0x3d,0x2e]];
export function colourOf(v,min,max,ramp=null){
 const s=max>min?Math.min(1,Math.max(0,(v-min)/(max-min))):0.5;
 if(ramp==='density')return Array(3).fill(Math.round(255*(1-s)));      // empty is white, solid is black
 const x=s*(STOPS.length-1),i=Math.min(STOPS.length-2,Math.floor(x)),f=x-i;
 return STOPS[i].map((c,k)=>Math.round(c+(STOPS[i+1][k]-c)*f));
}
/** Paint a field into an RGBA image ({width, height, data}): each pixel centre inside a triangle takes the field
 * interpolated there (S4); pixels outside the mesh, or outside the part the field is on, stay as they are. Returns the number of pixels painted; with
 * sample (a Float64Array of width × height), also the value painted at each pixel. */
export function paintField(image,record,name,transform,{min=null,max=null,sample=null,range='all'}={}){
 const mesh=meshOf(record),model=fieldModel(record,name,{range}),{xy,tri,nt}=mesh;
 if(model.absent)return 0;            // S14: a field given at the last step only is not drawn at another step
 const log=!!model.log,map=log?x=>Math.log10(Math.max(x,model.floor)):x=>x;   // a log field: by log10 of max(value, floor)
 const lo=model.flat?-1:map(min??model.min),hi=model.flat?1:map(max??model.max);   // flat: every value is the middle colour
 const nodal=model.where!=='triangles',v=model.values,mask=model.mask??null,p2=fieldSpec(record,name).interpolation==='p2',on=model.part?mesh.parts[model.part]:null;let painted=0;
 for(let t=0;t<nt;t++){
  if(on&&!on[t])continue;
  const mids=p2?p2Mids(mesh,t):null;
  const s=[0,1,2].map(k=>transform.toScreen([xy[2*tri[3*t+k]],xy[2*tri[3*t+k]+1]]));
  const x0=Math.max(0,Math.floor(Math.min(s[0][0],s[1][0],s[2][0]))),x1=Math.min(image.width-1,Math.ceil(Math.max(s[0][0],s[1][0],s[2][0])));
  const y0=Math.max(0,Math.floor(Math.min(s[0][1],s[1][1],s[2][1]))),y1=Math.min(image.height-1,Math.ceil(Math.max(s[0][1],s[1][1],s[2][1])));
  const det=(s[1][1]-s[2][1])*(s[0][0]-s[2][0])+(s[2][0]-s[1][0])*(s[0][1]-s[2][1]);if(!det)continue;
  for(let py=y0;py<=y1;py++)for(let px=x0;px<=x1;px++){
   const cx=px+0.5,cy=py+0.5;
   const l1=((s[1][1]-s[2][1])*(cx-s[2][0])+(s[2][0]-s[1][0])*(cy-s[2][1]))/det,l2=((s[2][1]-s[0][1])*(cx-s[2][0])+(s[0][0]-s[2][0])*(cy-s[2][1]))/det,l3=1-l1-l2;
   if(l1<0||l2<0||l3<0)continue;
   if(maskedTriangle(mask,tri,t)){const o=4*(py*image.width+px);if(sample)sample[py*image.width+px]=NaN;
    image.data[o]=MASK_GREY[0];image.data[o+1]=MASK_GREY[1];image.data[o+2]=MASK_GREY[2];image.data[o+3]=255;painted++;continue;}
   const value=p2?p2Value(v,tri,t,mids,[l1,l2,l3]):nodal?l1*v[tri[3*t]]+l2*v[tri[3*t+1]]+l3*v[tri[3*t+2]]:v[t];
   if(sample)sample[py*image.width+px]=value;
   if(value!==value){const o=4*(py*image.width+px);image.data[o]=MASK_GREY[0];image.data[o+1]=MASK_GREY[1];image.data[o+2]=MASK_GREY[2];image.data[o+3]=255;painted++;continue;}   // S16: no value
   const [r,g,b]=colourOf(model.flat?0:map(value),lo,hi,model.ramp),o=4*(py*image.width+px);
   image.data[o]=r;image.data[o+1]=g;image.data[o+2]=b;image.data[o+3]=255;painted++;
  }
 }
 return painted;
}
