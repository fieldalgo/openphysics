// Copyright 2026 Yongha Kim (FieldAlgo)
// SPDX-License-Identifier: Apache-2.0
// Presentation strings for the model library and the 3D CAD workspace.
import {koreanLabel} from './workspace-cad-history.mjs';
import {workerWhere} from './workspace-cad-worker-info.mjs';
import {CAD_UNITS,CAD_SURFACES_VERSION} from './workspace-cad-schema.mjs';
import {faceRole, PATTERN_LIMIT} from './workspace-cad-v8.mjs';
import {sameGroup, sameGroupWords} from './workspace-cad-contact.mjs';
/** The estimate's tetrahedra over what the target sizes alone give at and above which small features set the mesh
 * (stage 8: CAD_MESH_LIMIT then points to clean-up rather than to a larger mesh size). */
export const FEATURE_BOUND = 2;
/** Version 16 section 21: the curved surfaces' share of the count (the reply's graded_share) from which small features
 * are taken to be curved surfaces, which a larger curve tolerance coarsens and a larger mesh size does not. Below it,
 * thin walls (or local mesh sizes) set the count, and the sentence is the plain one. Measured: 22 to 79 % on 21 public
 * parts, 54 to 59 % on the two over the limit, 0.7 % on a flat 600 x 600 x 1 mm plate. The one place it is set. */
export const TOLERANCE_SHARE = 0.2;
const labels = new Map(Object.entries({
  Material: '재료', 'Waiting for a solid': '입체 생성 대기 중',
  'Place the first corner on the XY grid.': 'XY 격자를 클릭해 첫 꼭짓점을 찍으세요.',
  'Extrude a solid to enable meshing.': '입체를 돌출하면 메시를 생성할 수 있습니다.',
  'CAD sketch and extrusion': 'CAD 스케치와 돌출',
  'Finish or cancel the current CAD edit.': '현재 CAD 편집을 완료하거나 취소하세요.',
  'Dimension must be between 0.00001 and 1000000 mm': '치수는 0.00001 mm 이상 1,000,000 mm 이하로 입력하세요.',
  'CAD boundary reference does not resolve to one face': '경계조건이 참조하는 면을 하나로 식별할 수 없습니다.',
  'Every CAD source must name exactly one face before meshing.': '메시를 만들기 전에 모든 CAD 출처가 면 하나씩을 가리켜야 합니다.',
  'Duplicate CAD boundary condition': '같은 면에 고정 온도가 두 번 지정되었습니다.',
  'Fixed temperature must be between 1 and 2000 K': '고정 온도는 1 K 이상 2,000 K 이하로 입력하세요.',
  'CAD model': 'CAD 모델',
  'Blank CAD sketch': '빈 CAD 스케치',
  'Dimensioned sketch': '치수 스케치',
  'Blank 3D model': '빈 3D 모델', 'New blank 3D model': '새 빈 3D 모델', 'Sketch on XY': 'XY 평면에 스케치',
  'Push/pull face': '면 밀기·당기기', 'XY sketch': 'XY 스케치', 'Close outline': '윤곽 닫기',
  'Remove last point': '한 단계 뒤로', 'Cancel sketch': '스케치 취소', 'Plane Z': '스케치 평면 Z',
  'Extrusion height': '돌출 높이', 'Extrude solid': '돌출하기', 'XY sketch plane': 'XY 스케치 평면',
  'Click to place corners. Click the first point to close the outline.': '격자를 클릭해 꼭짓점을 찍으세요. 첫 점을 다시 클릭하면 윤곽이 닫힙니다.',
  'Set the height and extrude the solid.': '높이를 입력하고 돌출하기를 누르세요.',
  'Drag a face to move it. Drag empty space to rotate.': '면을 끌어 밀거나 당기세요. 빈 곳을 끌면 모델이 회전합니다.',
  'Choose an outer face of a sketched solid.': '스케치로 돌출한 입체의 바깥 면을 선택하세요.',
  'Face edit cancelled.': '면 편집을 취소했습니다.',
  'Use a closed outline with distinct corners and no crossing edges.': '서로 다른 꼭짓점으로 닫힌 윤곽을 그리세요. 변이 겹치거나 교차하면 안 됩니다.',
  'The extrusion must have a nonzero height.': '윗면은 아랫면보다 높아야 합니다. 돌출 높이를 확인하세요.',
  'Keep the solid inside the model domain, or enlarge the domain first.': '해석 영역 안에서 편집하세요. 더 큰 형상이 필요하면 해석 영역을 먼저 넓히세요.',
  'Draw a closed sketch before extruding.': '돌출하려면 먼저 닫힌 윤곽을 그리세요.',
  'No model chosen': '선택한 모델 없음', 'Untitled project · no model chosen': '제목 없는 프로젝트 · 선택한 모델 없음',
  'A mesh size is a number or a quantity such as 20 um.': '메시 크기는 숫자 또는 20 um처럼 단위가 있는 값으로 입력하세요.',
  'The section could not be drawn.': '단면을 그릴 수 없습니다.', 'Browser recovery': '브라우저 복구',
  'Use this run\'s inputs': '이 해석의 입력값 사용', 'Recompute this run to cut, probe or export CSV.': '단면, 지점 값 조회 또는 CSV 내보내기를 사용하려면 다시 계산하세요.',
  'Nodes': '절점', 'Tetrahedra': '사면체', 'Surface triangles': '표면 삼각형', 'Quality, min': '요소 품질 최솟값', 'Quality, median': '요소 품질 중앙값',
  'Meshing': '메시 생성 중', 'Solving': '해석 중', 'Running': '실행 중', 'Done': '완료', 'Finished': '끝남', 'Ready': '준비 완료',
  'Forming geometry': '형상 생성 중', 'Checking the mesh': '메시 검사 중', 'taking longer than the estimate': '예상 시간 초과',
  'A mesh job is running; wait for it or cancel it.': '메시 생성 중입니다. 완료될 때까지 기다리거나 취소하세요.',
  'Meshing cancelled; nothing kept.': '메시 생성을 취소했습니다. 메시를 저장하지 않았습니다.',
  'Run cancelled; nothing kept.': '해석을 취소했습니다. 결과를 저장하지 않았습니다.',
  'Fix 1 problem in Messages to mesh': '메시지에 표시된 문제를 해결한 뒤 메시를 생성하세요.',
  'Fix 1 problem in Messages to run': '메시지에 표시된 문제를 해결한 뒤 실행하세요.',
  // meshloom installed without its compiled kernel (model3d_api.MESHER_NO_KERNEL)
  'Meshing this model needs meshloom\'s compiled kernel, which this installation of meshloom lacks. Build it from a checkout with a Rust toolchain (python -m pip install maturin -e packages/meshloom), then restart Studio.': '이 모델의 메시를 만들려면 meshloom의 컴파일된 커널이 필요한데, 설치된 meshloom에 커널이 없습니다. 저장소를 내려받아 Rust 도구로 빌드한 뒤(python -m pip install maturin -e packages/meshloom) Studio를 다시 시작하세요.',
  'No model chosen · nothing to save yet': '선택한 모델 없음 · 아직 저장할 것 없음',
  'nothing to save yet': '아직 저장할 것 없음', 'browser recovery unavailable': '브라우저 복구를 쓸 수 없음',
  'Recent completed sessions can be restored from this browser only. Use File › Save for a file you can keep.':
   '최근 완료한 세션은 이 브라우저에서만 복원할 수 있습니다. 보관할 파일은 파일 › 저장을 쓰세요.',
  'No 3D model is kept in this browser.': '이 브라우저에 보관된 3D 모델이 없습니다.',
  'Optical workflow': '광학 작업 순서', 'Core width slider [nm]': '코어 폭 슬라이더 [nm]',
  'Correct the highlighted field or restore its last valid value first.': '강조된 입력란을 수정하거나 이전 유효 값을 복원하세요.',
  'Correct the highlighted fields or restore their last valid values first.': '강조된 입력란을 수정하거나 이전 유효 값을 복원하세요.',
  'Save As': '다른 이름으로 저장', 'Download again?': '다시 다운로드할까요?', 'Download again': '다시 다운로드',
  'The 3D frame is not in this file: save it on its page.': '3D 골조는 이 파일에 들어가지 않습니다. 골조 화면에서 따로 저장하세요.',
  'Letters, digits, spaces and . _ - ( ) only; .json is added if missing.': '영문자, 숫자, 공백, . _ - ( )를 사용하세요. 확장자가 없으면 .json을 붙입니다.',
  'Your browser saves to its Downloads folder, or asks where if you set it to.': '브라우저의 다운로드 폴더에 저장합니다. 브라우저 설정에 따라 저장 위치를 물어볼 수 있습니다.',
  'Your browser saves to its Downloads folder, or asks where if you set it to. If that folder already has a file of this name, the browser may add “ (1)” to the new one.': '브라우저 설정에 따라 다운로드 폴더에 저장하거나 위치를 물어봅니다. 같은 이름의 파일이 있으면 새 파일 이름에 “ (1)”이 붙을 수 있습니다.',
  'Your browser saves to its Downloads folder, or asks where if you set it to. This browser cannot write to the file, so later saves download again under this name and may add “ (1)”.': '브라우저 설정에 따라 다운로드 폴더에 저장하거나 위치를 물어봅니다. 이후 저장 시 같은 이름으로 다시 내려받으며 이름에 “ (1)”이 붙을 수 있습니다.',
  'Keep current': '현재 모델 유지', 'Replace current inputs?': '현재 입력값을 교체할까요?',
  'Save your current design first if you want to keep it.': '현재 설계를 보관하려면 먼저 저장하세요.',
  'Skip to workspace': '작업 공간으로 이동', 'Local workspace': '로컬 작업 공간',
  'Workspace pages': '작업 공간 페이지', Pages: '페이지', 'Workbench commands': '작업 명령',
  Library: '라이브러리', Model: '모델', Connections: '연결', Results: '결과', Compare: '비교',
  File: '파일', Edit: '편집', 'Open…': '열기…', 'Open file…': '파일 열기…', Save: '저장',
  'Save As…': '다른 이름으로 저장…', Export: '내보내기', 'Model file…': '모델 파일…',
  // stage 8b: one command for STEP and IGES files
  'Import CAD file…': 'CAD 파일 가져오기…',
  'Adds the solids of a STEP or IGES file (.step, .stp, .igs, .iges) to the open CAD model as bodies, or opens them as a new CAD model.':
    'STEP 또는 IGES 파일(.step, .stp, .igs, .iges)의 솔리드를 열린 CAD 모델에 바디로 더하거나, 새 CAD 모델로 엽니다.',
  'Session file…': '세션 파일…', 'Reset design': '설계 초기화', 'Save draft': '초안 저장',
  Project: '프로젝트', Undo: '실행 취소', Redo: '다시 실행', Geometry: '형상', Materials: '재료',
  Mesh: '메시', Study: '해석', 'Model setup': '모델 설정', Installed: '설치 목록', Physics: '물리',
  'Add physics': '물리 추가', 'Add coupling': '연성 추가', Run: '실행', Compute: '계산',
  'Model builder': '모델 트리', 'Model tree': '모델 트리', '3D model': '3D 모델',
  Parameters: '매개변수', 'Geometry 1': '형상 1', Domain: '해석 영역', 'Form result': '형상 생성 결과',
  'Heat transfer (3D)': '열전달 (3D)', 'Solid mechanics (3D)': '고체역학 (3D)', 'not set: add a fixed potential': '미설정: 고정 전위를 추가하세요',
  'not set: Add a fixed temperature': '미설정: 고정 온도를 추가하세요', 'Thermal conductivity': '열전도율', 'from Materials': '재료에서 가져옴',
  'Fixed temperature': '고정 온도', 'Heat source': '열원', 'Heat source density': '열원 밀도',
  Insulated: '단열', 'every other outer face': '나머지 모든 외부 면', 'Mesh 1': '메시 1',
  'Study 1 · Output times': '해석 1 · 출력 시각', 'Study 1 · Rotation speeds': '해석 1 · 회전수', 'Study 1 · Natural frequencies': '해석 1 · 고유진동수', 'Study 1 · Frequency': '해석 1 · 주파수', 'Study 1 · Steady': '해석 1 · 정상 상태', 'Study 1 · Time dependent': '해석 1 · 시간 의존',
  'no run yet': '아직 실행 기록 없음', '3D steady heat (experimental)': '3D 정상 상태 열전도 (실험 기능)',
  Settings: '설정', 'Selected object': '선택한 항목', 'Selected object settings': '선택한 항목 설정',
  Box: '직육면체', Layers: '적층', Extrude: '돌출', Cylinder: '원기둥', Sphere: '구',
  'Extrude comes with a later geometry step': '이 버전에서는 돌출을 추가할 수 없습니다.',
  Graphics: '그래픽', 'Interactive 3D view': '대화형 3D 보기', '3D view': '3D 보기',
  'Via in a layer stack (3D heat)': '적층 구조의 구리 비아 (3D 열전도)',
  'Copper via through a slab (3D heat)': '슬래브를 관통하는 구리 비아 (3D 열전도)',
  Iso: '등각 보기', Fit: '화면에 맞춤', Regions: '영역', 'Shown regions': '표시할 영역',
  Section: '단면', 'section plane': '단면 방향', 'section position': '단면 위치', none: '없음',
  'middle of a layer': '층 중앙', 'Middle of a layer…': '층 중앙 선택…', Apply: '적용', Shown: '표시 항목',
  'Mesh view': '메시 보기', Result: '결과', 'Mesh first': '먼저 메시를 생성하세요.', 'Run first': '먼저 해석을 실행하세요.',
  Names: '면 이름', Faces: '면 목록', 'Use for': '적용 대상', 'New selection': '새 선택 집합',
  'Boundary name': '경계 이름', 'boundary name': '경계 이름', 'Selection name': '선택 집합 이름',
  Selection: '선택 집합', Selections: '선택 집합', 'Temperature (K)': '온도 (K)', Temperature: '온도',
  'Selects only this face:': '이 면만 선택하는 이름', 'Shared with other faces:': '다른 면과 공유하는 이름',
  'No single name selects this face alone.': '이 면만 선택하는 이름이 없습니다.',
  'No name selects only this face.': '이 면만 선택하는 이름이 없습니다.',
  'Pick a face in the view or in the faces list.': '3D 보기나 면 목록에서 면을 선택하세요.',
  'Study sequence': '해석 순서', 'Study and messages': '해석 및 메시지', Messages: '메시지',
  'Workspace tools': '작업 공간 도구', 'Installed physics': '설치된 물리 모듈',
  'Checking the geometry…': '형상을 검사하는 중…', 'Checking the faces…': '면을 확인하는 중…',
  'Checking…': '확인 중…', 'No problems: the geometry passes the check.': '형상 검사를 통과했습니다.',
  '3D steady heat · Mesh 1 and Run': '3D 정상 상태 열전도 · 메시 1 생성 및 해석 실행',
  '3D model · not saved to a file': '3D 모델 · 파일에 저장되지 않음',
  'Nothing is computed until you press Run': '실행을 누르면 계산을 시작합니다.',
  'Study 1 · Steady: Run meshes the component and solves Heat transfer (3D).': '해석 1 · 정상 상태. 실행을 누르면 메시를 생성하고 3D 열전달을 계산합니다.',
  'Boxes, slab layers, extrudes, cylinders and spheres, checked by the server, meshed and solved in a separate process.': '서버에서 직육면체, 적층, 돌출, 원기둥, 구의 형상을 검사합니다. 메시 생성과 해석은 별도 프로세스에서 진행합니다.',
  'A 3D model of boxes, slab layers, extrudes, cylinders and spheres: Mesh 1 meshes it, Run solves steady heat.': '직육면체, 적층, 돌출, 원기둥, 구로 구성한 3D 모델입니다. 메시 1에서 메시를 생성하고 실행을 누르면 정상 상태 열전도를 계산합니다.',
  '3D view. Arrow keys rotate, Shift with arrow keys pans, plus and minus zoom, F fits, 1 to 6 choose the axis views, 0 the isometric view.': '3D 보기. 방향키로 회전하고 Shift와 방향키로 이동합니다. +와 −로 확대·축소하고 F로 화면에 맞춥니다. 1~6은 축 방향 보기, 0은 등각 보기입니다.',
  Name: '이름', name: '이름', Value: '값', Delete: '삭제', 'Add parameter': '매개변수 추가',
  'No parameters.': '매개변수가 없습니다.', unused: '사용 안 함', 'Move up': '위로 이동', 'Move down': '아래로 이동',
  Duplicate: '복제', 'Add layer': '층 추가', material: '재료', axis: '축', 'Element size': '요소 크기',
  '(optional)': '(선택 사항)', 'Restore last valid value': '이전 유효 값 복원',
  'Alt+Up and Alt+Down move the feature in the tree. A later feature takes the space it shares with an earlier one.': 'Alt+↑ 또는 Alt+↓로 형상 순서를 바꿉니다. 두 형상이 겹치면 트리에서 뒤에 있는 형상이 겹친 공간을 차지합니다.',
  'Pick a face in the view or the faces list, then Use for → New selection.': '3D 보기나 면 목록에서 면을 선택한 뒤, 적용 대상에서 새 선택 집합을 고르세요.',
  'Heat transfer (3D) takes each region\'s thermal conductivity from its material.': '3D 열전달 해석에서는 각 영역에 지정한 재료의 열전도율을 사용합니다.',
  'Steady heat conduction (thermal.steady3d). Every outer face without a fixed temperature is insulated.': '정상 상태 열전도 해석(thermal.steady3d)입니다. 고정 온도를 지정하지 않은 모든 외부 면은 단열입니다.',
  'Every outer face that no fixed temperature names is insulated (no heat crosses it).': '고정 온도를 지정하지 않은 외부 면은 모두 단열이므로 열이 통과하지 않습니다.',
  'Fixed temperature on': '고정 온도 경계', 'Use picked face': '선택한 면 사용', at: '지정값', 'Add fixed temperature': '고정 온도 추가',
  'Pick a face in the view first.': '먼저 3D 보기에서 면을 선택하세요.', 'Add Electric currents': '전류 해석 추가',
  'Heat source in': '열원 영역', of: '밀도', 'Add heat source': '열원 추가', On: '적용 경계', In: '적용 영역',
  'Add picked face': '선택한 면 추가', Remove: '제거', 'Temperature field': '온도장',
  'The mesh runs in a separate process on the Studio server; Cancel meshing ends it and keeps nothing. The mesh is not saved in the project file: mesh again after opening it.': 'Studio 서버의 별도 프로세스에서 메시를 생성합니다. 취소하면 생성 중인 메시를 폐기합니다. 프로젝트 파일을 다시 열면 메시를 새로 생성하세요.',
  Steady: '정상 상태', 'Time dependent': '시간 의존', 'Initial temperature': '초기 온도', 'Heat capacity': '열용량',
  'Run meshes the component (Mesh 1, reused when unchanged) and solves Heat transfer (3D) in a separate process.': '실행을 누르면 메시 1을 생성하고 별도 프로세스에서 3D 열전달을 계산합니다. 모델이 같으면 기존 메시를 사용합니다.',
  'Ready to run.': '실행할 준비가 됐습니다.', 'No run yet: press Run.': '아직 계산 결과가 없습니다. 실행을 누르세요.',
  'Compare needs two runs of this 3D model.': '이 3D 모델의 해석 결과가 두 개 있어야 비교할 수 있습니다.',
  'Cancel meshing': '메시 생성 취소', 'Cancel run': '해석 취소', 'Run (JSON)': '해석 결과 (JSON)',
  'Cut (CSV)': '단면 (CSV)', 'Surface (CSV)': '표면 (CSV)', 'Values (CSV)': '값 (CSV)', Probe: '지점 값 조회',
  'Export:': '내보내기', Details: '상세 정보', 'For support': '기술 지원 정보', 'Cancel': '취소',
  'Mesh is not available: see Messages.': '메시를 생성할 수 없습니다. 메시지를 확인하세요.',
  'The geometry cannot be formed: fix the problem shown in Messages.': '형상을 생성할 수 없습니다. 메시지에 표시된 문제를 수정하세요.',
  'Last shape that could be formed': '마지막으로 생성에 성공한 형상', 'Show a 3d component first.': '먼저 3D 구성요소를 여세요.',
  'Model library': '모델 라이브러리', 'Choose a starting model': '시작 모델 선택', 'Open model': '모델 열기',
  'Project name': '프로젝트 이름', Rename: '이름 변경', 'Return to the 3D model': '3D 모델로 돌아가기', 'Return to the model': '모델로 돌아가기',
  'The Studio server has not answered. You can open another model; what is going there may be lost.': 'Studio 서버가 답하지 않았습니다. 다른 모델을 열 수 있으며, 거기서 돌던 것은 잃을 수 있습니다.',
  'Wait for the 3D run to finish, or cancel it.': '3D 해석이 끝날 때까지 기다리거나 취소하세요.', 'Wait for the 3D mesh to finish, or cancel it.': '3D 메시가 만들어질 때까지 기다리거나 취소하세요.',
  '3D models (experimental)': '3D 모델 (실험 기능)', 'What this workspace supports': '지원 기능',
  'Choose a model': '모델 선택', 'Choose a model to start': '시작 모델을 선택하세요',
  'One workspace for model setup, studies and results. Check what can run before you start.': '모델 설정, 해석, 결과를 한곳에서 확인합니다. 시작할 모델을 선택하세요.',
  'A silicon substrate, an oxide layer and top silicon, with a copper via through the oxide. Build the 3D geometry, mesh it and solve steady heat. The via is meshed at 4 µm and the rest at 40 µm: the highest temperature rise is about 2 % below a converged solve.': '실리콘 기판과 상부 실리콘 사이의 산화막을 구리 비아가 관통합니다. 3D 형상을 편집하고 메시를 생성해 정상 상태 열전도를 해석합니다. 비아는 4 µm, 나머지는 40 µm로 나눕니다. 최고 온도 상승은 수렴한 풀이보다 약 2 % 낮습니다.',
  'Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)': '사각 비아가 적층 구조의 산화막을 관통합니다. 상부 Si의 기본 열원은 1e12 W/m³ (4 W)입니다.',
  'A copper via through a slab, 300 K at the bottom and 301 K at the top. The curved shape is drawn for display; the mesh follows it to within its size.': '구리 비아가 슬래브를 관통합니다. 아랫면은 300 K, 윗면은 301 K입니다. 메시는 요소 크기 범위에서 곡면을 근사합니다.',
  'Round via: one cylinder through the slab, in a meshloom builder shape': '원형 비아를 슬래브를 관통하는 원기둥으로 모델링합니다.',
  'Open in a new tab': '새 탭에서 열기', 'Save and replace': '저장 후 교체', 'Replace without saving': '저장하지 않고 교체',
  'Untitled project': '제목 없는 프로젝트', 'not saved to a file': '파일에 저장되지 않음', 'not in browser recovery yet': '브라우저 복구본 없음',
  'Check connection': '연결 확인', 'Reset layout': '화면 배치 초기화', 'Two runs of this 3D model': '3D 해석 결과 두 개',
  'Restore last session from this browser': '이 브라우저에서 마지막 세션 복원', 'Retry recovery storage': '복구 저장소 다시 시도',
  'Restore 3D model from this browser': '이 브라우저에서 3D 모델 복원', 'Retry 3D recovery': '3D 모델 복구 다시 시도',
  'Classic optical and thermal Studio ↗': '기존 광학·열전도 Studio ↗',
  'Use this tab\'s 3D model for recovery': '이 탭의 3D 모델을 복구본으로 사용',
  '3D CAD language': '3D CAD 표시 언어',
  'Electric currents': '전류', 'Electrical conductivity': '전기전도율', 'Ground': '접지', 'Fixed potential': '고정 전위',
  'Multiphysics': '다중 물리', 'Joule heating': '줄 발열', 'Times': '시간점', 'Set times': '시간점 설정',
  'from': '시작', 'to': '종료', 'in': '구간 수', 'steps': '구간', 'or a list': '또는 시간 목록',
  'Heat rate': '열전달률', 'Hottest point': '최고 온도 지점', 'Minimum temperature': '최저 온도',
  'Maximum temperature': '최고 온도', 'Show': '표시', 'Spatial dimension': '공간 차원',
  'Optical waveguide': '광 도파로', 'Optical mode solver': '광 모드 해석기', 'Steady heat conduction': '정상 상태 열전도',
  'Heat conduction solver': '열전도 해석기', 'Electric current and heat solver': '전류 및 열전도 해석기',
  'Heated silicon waveguide': '가열된 실리콘 도파로', 'Heat → optical modes · coupled': '열 → 광 모드 연성 해석',
  "Temperature, max (whole model)": "최고 온도 (모델 전체)",
  "Temperature, min (whole model)": "최저 온도 (모델 전체)",
  "Total heat source": "총 열원 출력",
  "Energy balance residual": "에너지 수지 잔차",
  "Expected heat rate": "예상 열전달률",
  "Heat rates": "열전달률",
  "Heat rate: positive into the model, negative out of it (a fixed temperature that removes heat shows a negative rate).": "열전달률은 모델로 들어올 때 양수, 빠져나갈 때 음수입니다. 열을 방출하는 고정 온도 경계에서는 음수로 표시됩니다.",
  "Surface temperature": "표면 온도",
  "(surface)": "(표면)",
  "Time": "시간",
  "Colours": "색상 범위",
  "Whole run": "전체 해석",
  "This time": "현재 시간",
  "Runs compared": "비교할 해석 결과",
  "Same inputs.": "입력값이 같습니다.",
  "Inputs that differ": "서로 다른 입력값",
  "Quantity": "물리량",
  "Run A": "해석 A",
  "Run B": "해석 B",
  "No completed runs in this session": "이 세션에는 완료된 해석이 없습니다.",
  "This tab was opened for one 3D model: it offers no browser recovery and keeps none. Use File › Save for a file you can keep.": "이 탭은 3D 모델 하나를 따로 열며 브라우저 복구본을 만들지 않습니다. 작업을 보관하려면 파일 › 저장을 선택하세요.",
  "Use current notebook for recovery": "현재 노트북을 복구본으로 사용",
  "Valid input changes are kept automatically for recovery in this browser. Use File › Save for a file with the results.": "유효한 입력 변경 사항은 이 브라우저의 복구본에 자동으로 보관합니다. 결과까지 파일로 보관하려면 파일 › 저장을 선택하세요.",
  "Restore recent inputs from this browser": "이 브라우저의 최근 입력 복원",
  "Panel dividers: drag or use Left/Right on wide screens. Shift for larger steps; Escape cancels a drag.": "넓은 화면에서는 경계선을 드래그하거나 좌우 방향키로 패널 너비를 조절합니다. Shift를 누르면 더 크게 이동하고 Esc로 드래그를 취소합니다.",
  "Browser copy": "브라우저 복구본",
  "Save the project to keep the result maps: browser recovery keeps only the runs' values.": "결과 지도를 보관하려면 프로젝트를 저장하세요. 브라우저 복구본은 실행의 값만 보관합니다.",
  "Open browser copy…": "브라우저 복구본 열기…",
  "Restore browser copy…": "브라우저 복구본 복원…",
  "Open a project, session or model file (Ctrl+O)": "프로젝트, 세션 또는 모델 파일 열기 (Ctrl+O)",
  "Save the project file: every model with its runs (Ctrl+S)": "모든 모델과 해석 결과를 프로젝트 파일에 저장 (Ctrl+S)",
  "Undo input edit (Ctrl/Cmd+Z outside text fields)": "입력 편집 취소 (입력란 밖에서 Ctrl/Cmd+Z)",
  "Redo input edit (Ctrl/Cmd+Shift+Z)": "입력 편집 다시 실행 (Ctrl/Cmd+Shift+Z)",
  "List the physics providers installed with Studio": "Studio에 설치된 물리 모듈 표시",
  "Checking Studio compatibility…": "Studio 호환성 확인 중…",
  "The name is written to the project file on the next File › Save. A name set here stays when Save As uses another file name.": "파일 › 저장을 누르면 이 이름을 프로젝트 파일에 기록합니다. 다른 이름으로 저장해도 프로젝트 이름은 유지됩니다.",
  "Electric currents (3D)": "전류 (3D)",
  "Insulating": "전기 절연",
  "Potential": "전위",
  "Electric potential": "전위",
  "Fixed potential on": "고정 전위 경계",
  "Ground on": "접지 경계",
  "Compare of thermoelectric runs comes later.": "열전 해석의 비교는 아직 지원하지 않습니다.",
  "Add fixed potential": "고정 전위 추가",
  "Add ground": "접지 추가",
  "Remove Electric currents": "전류 해석 제거",
  "Electromagnetic heating": "전자기 발열",
  "Electric currents → Heat transfer: each tetrahedron is heated by J·E, constant in it (a one-way coupling).": "전류에서 열전달로 이어지는 단방향 연성입니다. 각 사면체 요소에서는 일정한 J·E 값으로 열이 발생합니다.",
  "Each region's electrical conductivity comes from its material (S/m, constant); an insulator needs a small positive value.": "각 영역에는 지정한 재료의 일정한 전기전도율(S/m)을 사용합니다. 절연체에는 작은 양수를 입력하세요.",
  "Steady DC conduction (joule.steady3d with Heat transfer (3D)). Every outer face without a fixed potential is electrically insulating. A fixed potential of 0 V is a ground.": "정상 상태 직류 전도와 3D 열전달을 해석합니다(joule.steady3d). 고정 전위를 지정하지 않은 외부 면은 전기적으로 절연됩니다. 0 V 고정 전위는 접지입니다.",
  "Every outer face that no fixed potential names is electrically insulating (no current crosses it).": "고정 전위를 지정하지 않은 외부 면은 전기적으로 절연되어 전류가 통과하지 않습니다.",
  "Time settings removed; Undo restores them.": "시간 설정을 제거했습니다. 실행 취소로 복원할 수 있습니다.",
  "Uniform at t = 0, 1 to 2000 K; at t = 0 it must equal every fixed temperature.": "t = 0일 때 균일한 1~2000 K를 사용합니다. 초기 온도는 모든 고정 온도와 같아야 합니다.",
  "The time-dependent study takes each region's heat capacity (J/(m³ K), 1e3 to 1e8) from its material.": "시간 의존 해석은 각 영역에 지정한 재료의 체적 열용량을 사용합니다. 허용 범위는 1e3~1e8 J/(m³ K)입니다.",
  "Add Heat transfer (3D) first: add a fixed temperature.": "고정 온도를 추가해 먼저 3D 열전달을 설정하세요.",
  "Runs stay in this tab when you switch models; this browser can bring completed runs back after you close it.": "모델을 바꿔도 이 탭에 해석 결과가 남습니다. 탭을 닫은 뒤에도 이 브라우저에서 완료된 해석을 복원할 수 있습니다.",
  "Enter a length: a number, a quantity such as 12 um, a parameter name or an expression.": "길이를 숫자, 단위가 있는 값(예: 12 um), 매개변수 이름 또는 식으로 입력하세요.",
  "Physics providers installed with this Studio, read from the server as data.": "서버에서 불러온 Studio의 설치된 물리 모듈입니다.",
  "Open to list the physics providers installed with Studio.": "열면 설치된 물리 모듈을 확인할 수 있습니다.",
  "No layer lies inside the domain": "해석 영역 안에 층이 없습니다.",
  "Show the model first.": "먼저 모델을 여세요.",
  "The geometry cannot be formed; fix the problem in Messages first.": "형상을 생성할 수 없습니다. 먼저 메시지에 표시된 문제를 수정하세요.",
  "too fine": "메시가 너무 촘촘함",
  "refused": "생성 불가",
  "No files chosen": "선택한 파일 없음",
  "ground boundary name": "접지 경계 이름",
  "region": "영역",
  "Download": "다운로드",
  "File name": "파일 이름",
  "Close": "닫기",
  "Recompute": "다시 계산",
  "Save a copy…": "사본 저장…",
  "Surface temperature difference B − A, blue at its minimum and red at its maximum. Arrow keys rotate, plus and minus zoom, F fits.": "표면 온도 차이 B − A입니다. 파란색은 최솟값, 빨간색은 최댓값입니다. 방향키로 회전하고 +와 −로 확대·축소하며 F로 화면에 맞춥니다.",
  "Edit the core, calculate optical modes, compare fields and save results.": "코어를 편집하고 광 모드를 계산한 뒤, 장 분포를 비교하고 결과를 저장합니다.",
  "2D cross section in silica · rectangles, circles, polygons · wavelength and core mesh": "실리카 2D 단면 · 직사각형, 원, 다각형 · 파장과 코어 메시",
  "Set a plate's conductivity, heat source and sides, then compute temperature and heat flux.": "판의 열전도율, 열원, 경계를 정한 뒤 온도와 열유속을 계산합니다.",
  "2D rectangle · uniform k and source · fixed temperature, insulation, flux or convection per side": "2D 직사각형 · 균일한 열전도율과 열원 · 면별 고정 온도, 단열, 열유속 또는 대류",
  "Place conductors in a rectangle, set potentials and cooling, then compute Joule heating.": "직사각형에 도체를 놓고 전위와 냉각을 정한 뒤 줄 발열을 계산합니다.",
  "2D named material regions in mm · constant or linear-resistivity σ(T) · potential or current and temperature, flux or convection per side": "mm 단위 2D 재료 영역 · 상수 또는 선형 비저항 σ(T) · 면별 전위 또는 전류, 온도 또는 열유속·대류",
  "Steady heat under a heater gives n(T) to a silicon core's optical modes on one mesh.": "히터 아래 정상 열전달이 한 메시에서 실리콘 코어의 광 모드에 n(T)를 줍니다.",
  "Run eddy-current, induction heating or machine examples, then step through their fields in time, by frequency or by angle.": "와전류, 유도 가열, 회전기 예제를 실행한 뒤, 시각, 주파수, 각도마다 장을 넘겨 봅니다.",
  "Edit a plate's or shell's plies, edges and loads, then read deflection and forces.": "판이나 셸의 플라이, 가장자리, 하중을 고친 뒤 처짐과 힘을 읽습니다.",
  "Open a 2D flow, heat, porous-media, semiconductor, species-transport, topology, periodic-cell or actuator document, edit its values, run it, and read its fields.": "2D 유동, 열전달, 다공성 매질, 반도체, 화학종 수송, 위상 최적화, 주기 셀, 정전 구동 문서를 열고 값을 고쳐 실행한 뒤 장을 읽습니다.",
  "2D magnetics": "2D 자기",
  "Eddy currents, induction heating and rotating machines · 2D": "와전류, 유도 가열, 회전기 · 2D",
  "2D planar or axisymmetric · eddy currents in time or at frequencies · core loss · machines turning or swept by angle · shapes edited in the document": "2D 평면 또는 축대칭 · 시간 영역이나 주파수의 와전류 · 철손 · 회전하거나 각도로 훑는 회전기 · 모양은 문서에서 고침",
  "Plates and shells": "판과 셸",
  "Static plates and shells · laminates": "정적 판과 셸 · 적층",
  "Rectangular plates · cylinder, sphere or plane shells · isotropic or ply stacks · static only": "직사각형 판 · 원통, 구, 평면 셸 · 등방성 또는 플라이 적층 · 정적만",
  "2D physics": "2D 물리",
  "3D frames": "3D 골조",
  "Frames and trusses · forces, modes, buckling": "골조와 트러스 · 부재력, 모드, 좌굴",
  "Build or open a 3D frame, load it, run it, and read the section-force diagrams or its modes.": "3D 골조를 만들거나 열고 하중을 준 뒤 실행해 단면력도나 모드를 읽습니다.",
  "Straight beams and truss bars · static, modes, buckling · loads inside members, springs": "곧은 보와 트러스 부재 · 정적, 모드, 좌굴 · 부재 안 하중, 스프링",
  "3D frames: straight beams and truss bars in space, static with loads inside members and springs, modes and buckling; section-force diagrams with every point-load jump marked, reactions, end forces and the largest normal stress; Cancel ends a run.": "3D 골조: 공간의 곧은 보와 트러스 부재. 부재 안 하중과 스프링이 있는 정적 해석, 모드와 좌굴; 모든 집중 하중의 불연속을 표시한 단면력도, 반력, 부재 끝 힘과 가장 큰 수직 응력; 취소로 실행을 멈춥니다.",
  "2D magnetics: planar or axisymmetric eddy currents in time or at frequencies, core loss, induction heating of a body of revolution, rotating machines turning in time or swept by rotor angle; shapes are edited in the document, the page edits values.": "2D 자기: 시간 영역이나 주파수에서의 평면 또는 축대칭 와전류, 철손, 회전체의 유도 가열, 시간에 따라 돌거나 회전자 각도로 훑는 회전기. 모양은 문서에서 고치고, 페이지는 값을 고칩니다.",
  "Plates and shells: static rectangular plates and cylinder, sphere or plane shells, isotropic or ply stacks, with their edges and loads.": "판과 셸: 정적 직사각형 판과 원통, 구, 평면 셸. 등방성 또는 플라이 적층, 가장자리와 하중.",
  "2D physics: steady Stokes or Navier–Stokes flow, planar or axisymmetric, conjugate heat in solids cooled by a fluid, Darcy flow in porous media, steady or in time, Biot consolidation, steady drift–diffusion in semiconductors with a bias sweep, electrochemical current distributions, steady or in time, planar contact with friction or large sliding, diluted species with mass-action reactions, steady or in time, minimum-compliance topology optimization, the effective stiffness or conductivity of a periodic cell, and the voltage up to which an elastic electrode is stable, with arrows, streamlines, the deformed shape, per-boundary flow rates, forces, heat rates, currents and species inflows, the contact pressure along each pair, the mass, energy, current, charge or force balance, warnings, the convergence or time history or the current–voltage curve, and a time, bias or load-path slider; Cancel ends a run.": "2D 물리: 평면 또는 축대칭의 정상 스토크스·나비에–스토크스 유동, 유체가 식히는 고체의 열전달, 다공성 매질의 정상 또는 시간에 따른 다르시 유동, Biot 압밀, 바이어스를 훑는 반도체의 정상 드리프트–확산, 정상 또는 시간에 따른 전기화학 전류 분포, 마찰이나 큰 미끄러짐이 있는 평면 접촉, 질량 작용 반응이 있는 묽은 화학종의 정상 또는 시간에 따른 수송, 순응도 최소 위상 최적화, 주기 셀의 유효 강성 또는 열전도도, 탄성 전극이 안정한 전압의 한계. 화살표, 유선, 변형 모양, 경계별 유량·힘·열량, 전류와 화학종 유입량, 짝을 따른 접촉 압력, 질량·에너지·전류·전하·힘 수지, 경고, 수렴 또는 시간 이력이나 전류–전압 곡선, 시간·바이어스·하중 경로 슬라이더; 취소로 실행을 멈춥니다.",
  "Flow, heat, porous media, semiconductors, species, topology, periodic cells, actuators · 2D": "유동, 열전달, 다공성 매질, 반도체, 화학종 수송, 위상 최적화, 주기 셀, 정전 구동 · 2D",
  "Stokes or Navier–Stokes · planar or axisymmetric · conjugate heat in solids and a fluid · Darcy flow in porous media, steady or in time, and Biot consolidation · diluted species with reactions, steady or in time · minimum-compliance topology · effective stiffness or conductivity of a cell · the voltage an elastic electrode survives · arrows, streamlines, boundary forces and heat rates, a time slider": "스토크스 또는 나비에–스토크스 · 평면 또는 축대칭 · 고체와 유체의 열전달 · 다공성 매질의 다르시 유동, 정상 또는 시간에 따라, 그리고 Biot 압밀 · 반응이 있는 묽은 화학종, 정상 또는 시간에 따라 · 순응도 최소 위상 최적화 · 셀의 유효 강성 또는 열전도도 · 탄성 전극이 견디는 전압 · 화살표, 유선, 경계 힘과 열량, 시간 슬라이더",
"Particles and rays": "입자와 광선",
  "Paths of particles and light in 3D": "3D 속 입자와 빛의 경로",
  "Open a particle or ray document, run it, and follow its paths in time to where they arrive.": "입자나 광선 문서를 열어 실행한 뒤, 경로가 어디에 도착하는지 시각을 따라 봅니다.",
  "Charges in electric and magnetic fields · spheres in a flow · light rays · documents are not edited here": "전기장과 자기장 속 전하 · 유동 속 구 · 광선 · 문서는 여기서 고치지 않음",
  "Particles and rays: charged particles, spheres carried by a flow and light rays through a 3D component, drawn up to each output time with the arrivals per boundary; up to 2,000 paths are drawn and all are counted. Documents are opened and run, not edited.": "입자와 광선: 3D 구성 요소를 지나는 전하 입자, 유동에 실린 구, 광선. 출력 시각마다 그때까지의 경로와 경계별 도착을 보여 줍니다. 경로는 2,000개까지 그리고 모두 셉니다. 문서는 열어서 실행만 하고 고치지 않습니다.",
  "500 × 220 nm core on oxide · 2 µm heater 1.1 µm above · bottom at 300 K · λ 1550 nm": "산화막 위 500 × 220 nm 코어 · 1.1 µm 위에 폭 2 µm 히터 · 바닥 300 K · 파장 1550 nm",
  "Optical: up to 8 rectangles, circles or polygons of ten lossless materials (silicon, silicon nitride, silica, air, sapphire, lithium niobate, InP, GaAs, CaF2, MgF2) in a silica background; wavelength 1400–1700 nm, core mesh 20–60 nm, 1 to 8 modes (Modes to find, 2 by default). File › Save keeps the inputs, the runs and the comparison.": "광학은 실리카 배경에서 무손실 재료 10종(실리콘, 질화규소, 실리카, 공기, 사파이어, 니오브산리튬, InP, GaAs, CaF₂, MgF₂)으로 직사각형·원·다각형을 최대 8개 구성합니다. 파장은 1400~1700 nm, 코어 메시 크기는 20~60 nm, 모드는 1~8개(기본 2개)입니다. 파일 › 저장으로 입력, 해석 결과, 비교를 보관합니다.",
  "Steady heat: one homogeneous rectangle with constant conductivity and source; each side insulated, at fixed temperature, with inward heat flux or with convection. File › Save keeps the plate inputs; heat results stay in this tab.": "정상 상태 열전도는 일정한 열전도율과 열원을 가진 균질 직사각형을 해석합니다. 각 변에는 단열, 고정 온도, 유입 열유속 또는 대류를 지정합니다. 파일 › 저장은 판의 입력을 보관하며 열 해석 결과는 이 탭에 남습니다.",
  "Joule heating: a rectangle in mm with up to 8 rectangles, circles or polygons over a background material, up to 6 materials with thermal conductivity and a constant or linear-resistivity electrical conductivity; each side insulating, at fixed potential or with inward current, and insulated, at fixed temperature, with inward heat flux or with convection. Temperature-dependent materials iterate (Picard, or Newton chosen under Study). File › Save keeps the inputs; Joule heating results stay in this tab.": "줄 발열에서는 mm 단위 직사각형 배경 위에 직사각형·원·다각형을 최대 8개 배치하고 재료를 최대 6개 사용합니다. 재료마다 열전도율과 상수 또는 선형 비저항 전기전도율을 지정합니다. 각 변에는 전기 절연·고정 전위·유입 전류와 단열·고정 온도·유입 열유속·대류 조건을 지정합니다. 온도 의존 재료는 반복 계산하며 해석 설정에서 Picard나 Newton을 선택합니다. 파일은 입력을 저장하고 줄 발열 결과는 이 탭에 남습니다.",
  "Heated silicon waveguide: a multiphysics model of steady heat and optical modes on one mesh. Add or remove physics and couplings, check them before running, and run every physics in solve order. File › Save keeps the model with its runs, their names and pins, and the without-heater results.": "가열된 실리콘 도파로는 하나의 메시에서 정상 상태 열전도와 광 모드를 함께 풉니다. 물리와 연성을 추가·제거하고 실행 전에 점검할 수 있습니다. 파일 › 저장으로 모델, 해석 기록과 이름, 고정한 결과, 히터 없는 비교 결과를 보관합니다.",
  "Choosing a model sets which physics it solves. Dimensions you entered and runs you completed are kept, and Undo takes the choice back between the optical, steady heat and Joule heating models. The heated silicon waveguide has its own Undo for its edits: to leave it, choose another model here.": "모델을 선택하면 해석 대상 물리가 정해집니다. 입력한 치수와 완료된 해석은 유지됩니다. 광학·정상 상태 열전도·줄 발열 모델 간 전환은 실행 취소로 되돌릴 수 있습니다. 가열된 도파로의 편집 이력은 별도이며 이곳에서 다른 모델로 전환할 수 있습니다.",
  "Opens a project file (every model of a tab), a session file (a model with its runs) or a model file.": "프로젝트, 세션 또는 모델 파일을 엽니다.",
  "Saves the project file: every model of this tab with its runs. Writes the file chosen with Save As again, or asks where the first time.": "이 탭의 모든 모델과 해당 해석 결과를 프로젝트 파일에 저장합니다.",
  "Saves the project file under a name you choose.": "지정한 이름으로 프로젝트를 저장합니다.",
  "Downloads the model file: the model inputs only, without runs or computed results.": "모델 입력을 파일로 내려받습니다.",
  "Saves the shown model with its runs to a session file, which older Studios open.": "현재 모델과 해석 결과를 세션 파일로 내보냅니다.",
  "Opens a project file, a session file (a model with its runs and comparison) or a model file. A file is the portable copy; browser recovery stays in this browser.": "프로젝트, 세션 또는 모델 파일을 엽니다. 브라우저 복구본은 이 브라우저에 보관됩니다.",
  "Saves every model of this tab, with its completed runs, names, pins and comparison, to one project file.": "완료된 해석, 이름, 고정 결과, 비교를 포함해 이 탭의 모든 모델을 프로젝트 파일 하나에 저장합니다.",
  // Day 83-90 acceptance: English that remained on the Korean CAD path (messages, footer, refusals, labels).
  'Choose a model to begin. File › Save keeps every model of this tab in one project file, with the optical and multiphysics runs; heat and Joule heating results stay in this tab.':
    '모델을 선택하세요. 파일 › 저장은 이 탭의 모든 모델을 광학·다중 물리 해석 결과와 함께 프로젝트 파일 하나에 저장합니다. 열전도·줄 발열 결과는 이 탭에만 남습니다.',
  '3D model saved in the project file': '3D 모델 · 프로젝트 파일에 저장됨',
  'kept for recovery in this browser': '이 브라우저 복구본에 보관됨', 'updating browser recovery': '브라우저 복구본 갱신 중',
  'browser recovery unavailable': '브라우저 복구 사용 불가', 'browser recovery changed in another tab': '다른 탭에서 브라우저 복구본이 바뀜',
  opened: '열림', 'no model chosen': '모델 선택 안 함', 'recovered from this browser': '이 브라우저에서 복구함',
  'Resize model tree': '모델 트리 너비 조절', 'Resize properties panel': '속성 창 너비 조절',
  'Drag or use Left/Right. Shift: larger step. Home/End: limits. Escape: cancel drag.':
    '끌거나 왼쪽·오른쪽 방향키를 누르세요. Shift: 크게 이동, Home/End: 끝까지, Esc: 끌기 취소.',
  'Your browser may have added “ (1)” to the file name.': '브라우저가 파일 이름 뒤에 “ (1)”을 붙였을 수 있습니다.',
  'Temperature of the run on the surfaces, blue at the minimum and red at the maximum. Arrow keys rotate, Shift with arrow keys pans, plus and minus zoom, F fits, 1 to 6 choose the axis views, 0 the isometric view. Clicking a surface probes the temperature there.':
    '해석 결과의 표면 온도입니다. 최저는 파란색, 최고는 빨간색입니다. 방향키로 회전하고 Shift와 방향키로 이동합니다. +와 −로 확대·축소하고 F로 화면에 맞춥니다. 1~6은 축 방향 보기, 0은 등각 보기입니다. 표면을 클릭하면 그 지점의 온도를 조회합니다.',
  'Surface temperature': '표면 온도', 'Temperature': '온도',
  'Run study': '해석 실행', 'Study steps appear once you choose an application.': '모델을 선택하면 해석 단계가 표시됩니다.',
  'Unsupported session format or run count.': '지원하지 않는 세션 형식이거나 해석 결과 수가 맞지 않습니다.',
  'Current inputs and results kept.': '현재 입력값과 결과를 유지합니다.', 'Current inputs kept.': '현재 입력값을 유지합니다.',
  'The current model and its runs are kept.': '현재 모델과 해석 결과를 유지합니다.',
  'Provide a positive finite conductivity in W/(m K).': '열전도율은 0보다 큰 유한한 값(W/(m·K))으로 입력하세요.',
  'Provide a nonnegative finite heat source in W/m³.': '체적 발열률은 0 이상의 유한한 값(W/m³)으로 입력하세요.',
  'Reselect every unresolved temperature face before solving.': '해석하기 전에 미해결 온도 경계의 면을 모두 다시 선택하세요.',
  // the worker's CAD_UNRESOLVED sentence from version 10 on (thermal and electric conditions alike)
  'Reselect unresolved boundary conditions before meshing or solving': '풀리지 않은 경계 조건을 메시를 만들거나 풀기 전에 다시 고르세요',
  'Assign a fixed face temperature before running.': '해석하기 전에 면에 고정 온도를 지정하세요.',
  'A 3D computation is running. Try again when it finishes.': '다른 3D 계산이 진행 중입니다. 끝난 뒤 다시 시도하세요.',
  'Steady heat exceeded its time limit.': '정상 열해석이 제한 시간을 넘었습니다.',
  'The study run exceeded its time limit.': '해석 실행이 제한 시간을 넘었습니다.',
  'The steady heat worker did not finish.': '정상 열해석 작업이 끝나지 않았습니다.',
  'The steady heat solve failed its heat balance check.': '정상 열해석 해가 열수지 검사를 통과하지 못했습니다.',
  'Provide a positive target size in mm.': '목표 요소 크기는 0보다 큰 값(mm)으로 입력하세요.',
  'Provide a curve tolerance in mm that is positive and at most the target size.': '곡선 허용오차(mm)는 0보다 크고 목표 요소 크기 이하인 값으로 입력하세요.',
  // version 16 section 28.1: the steady heat run's element order
  'element_order is the whole number 1 or 2, or left out.': 'element_order는 정수 1 또는 2이거나, 빼야 합니다.',
  'element_order is 1 (linear tetrahedra) or 2 (ten-node tetrahedra).': 'element_order는 1(선형 사면체) 또는 2(10절점 사면체)입니다.',
  'element_order is a setting of the steady heat run; a study gives its own.': 'element_order는 정상 열해석 실행의 설정입니다. 스터디는 자기 값을 씁니다.',
  'Install meshloom with its compiled kernel to generate a mesh.': '메시를 생성하려면 컴파일된 커널이 포함된 meshloom을 설치하세요.',
  'The compiled meshloom kernel is unavailable.': '컴파일된 meshloom 커널을 사용할 수 없습니다.',
  'Estimated tetrahedron count exceeds the Studio limit.': '예상 사면체 수가 Studio 한도를 넘습니다.',
  'The tetrahedron count exceeds the Studio limit.': '사면체 수가 Studio 한도를 넘습니다.',
  'A version 6 document carries its own materials and heat sources.': '버전 6 문서는 재료와 열원을 문서 안에 담습니다.',
  'This Studio server cannot upgrade a CAD document of this version yet.': '이 Studio 서버는 아직 이 버전의 CAD 문서를 올릴 수 없습니다.',
  'CAD volume meshing timed out.': 'CAD 체적 메시 생성이 제한 시간을 넘었습니다.',
  'The volume mesh worker did not finish.': '체적 메시 작업이 끝나지 않았습니다.',
  'Extrude a solid before meshing.': '메시를 생성하기 전에 입체를 돌출하세요.',
  'The CAD document exceeds 128 KiB.': 'CAD 문서가 128 KiB를 넘습니다.',
  'The CAD document, without its files\' text, exceeds 128 KiB.': 'CAD 문서가 파일 텍스트를 빼고도 128 KiB를 넘습니다.',
  'The CAD worker exceeded its time limit.': 'CAD 작업기가 제한 시간을 넘었습니다.',
  'h_list is 1 to 16 sizes in mm, for a mesh, in place of h_mm.': 'h_list는 메시에서 h_mm 대신 주는 1~16개의 크기(mm)입니다.',
  'The CAD worker stopped unexpectedly before it could answer.': 'CAD 작업기가 답하기 전에 예기치 않게 멈췄습니다.',
  'The CAD request was stopped.': 'CAD 요청을 멈췄습니다.',
  'The SolidCore worker could not return a valid reply.': 'SolidCore 작업기가 올바른 응답을 돌려주지 못했습니다.',
  'The STEP file is not valid UTF-8 text.': 'STEP 파일이 올바른 UTF-8 텍스트가 아닙니다.',
  'The STEP file holds a control character (U+0000 to U+001F) other than CR, LF and TAB.': 'STEP 파일에 CR, LF, TAB 밖의 제어 문자(U+0000–U+001F)가 들어 있습니다.',
  // version 13: the server's STEP refusal of an assembly (cad_replay.step_export), in Studio's words and
  // in the earlier sentence of the server's first version
  'An assembly cannot be exported to STEP in this version. Export each part from a part document of its own; the mesh and results of the assembly export as usual.':
    '이 버전에서는 조립체를 STEP으로 내보낼 수 없습니다. 각 부품은 자기 부품 문서에서 내보내세요. 조립체의 메시와 결과는 보통처럼 내보낼 수 있습니다.',
  'An assembly is not exported as STEP in this version.': '이 버전에서는 조립체를 STEP으로 내보내지 않습니다.',
  'A STEP file is at most 10485760 bytes.': 'STEP 파일은 10485760바이트까지입니다.',
  'A CAD request body is at most 21102592 bytes.': 'CAD 요청 본문은 21102592바이트까지입니다.',
  'A version 7 document carries its own materials and heat sources.': '버전 7 문서는 재료와 열원을 문서 안에 담습니다.',
  'A version 8 document carries its own materials and heat sources.': '버전 8 문서는 재료와 열원을 문서 안에 담습니다.',
  'The SolidCore worker is not installed on this Studio server.': '이 Studio 서버에 SolidCore CAD 작업기가 설치되어 있지 않습니다.',
  'The CAD worker is not installed on this Studio server. Install the CAD worker of this release (openphysics-cad-worker) with pip install "openphysics[cad]", or set OPENPHYSICS_CAD_WORKER to the path of a worker built from these sources (tools/studio_cad/build.py).': '이 Studio 서버에 CAD 작업기가 설치되어 있지 않습니다. 이 릴리스의 CAD 작업기(openphysics-cad-worker)를 pip install "openphysics[cad]"로 설치하거나, OPENPHYSICS_CAD_WORKER에 이 소스로 지은 작업기의 경로를 지정하세요(tools/studio_cad/build.py).',
  'The CAD worker is busy. Try again.': 'CAD 작업기가 사용 중입니다. 다시 시도하세요.',
  'The installed CAD worker has an incompatible version.': '설치된 CAD 작업기의 버전이 맞지 않습니다.',
  'The installed CAD worker lacks the planar boundary adapter.': '설치된 CAD 작업기에 평면 경계 변환기가 없습니다.',
  'CAD replay exceeded its time limit.': 'CAD 재생성이 제한 시간을 넘었습니다.',
  'The SolidCore worker could not return a valid body.': 'SolidCore CAD 작업기가 유효한 입체를 만들지 못했습니다.',
  'The installed CAD worker gives no points for curved edges.': '설치된 CAD 작업기가 휘어진 모서리의 점을 주지 않습니다.',
  'face_geometry is true or false.': 'face_geometry는 true 또는 false입니다.',
  'A defeature survey names a body by its ID: 1 to 64 letters, digits, _, . or -.':
   '정리할 형상 찾기는 바디를 ID로 지정합니다: 1~64자의 영문자, 숫자, _, . 또는 -.',
}));

// Match whole interface messages. Captures carry model identifiers, expressions and units verbatim.
// The models of the open and save notices (modelsText): "Blank CAD sketch (3 runs)", "A (2 runs, the comparison) and B (no runs)".
const modelPart = part => /^(\d+) runs?$/.test(part) ? `해석 결과 ${part.split(' ')[0]}개`
  : ({'no runs': '해석 결과 없음', 'the comparison': '비교', 'the without-heater result': '히터 없는 결과', inputs: '입력값'})[part] ?? part;
function modelsKorean(text) {
  const items = [...text.matchAll(/(.+?)(?: \(([^()]*)\))?(?:, | and |$)/g)].filter(m => m[0]);
  return items.map(([, title, parts]) => (labels.get(title) ?? title) + (parts ? ` (${parts.split(', ').map(modelPart).join(', ')})` : '')).join(', ');
}
// One " · " part of the project header and status footer ("plate-demo · plate-demo.json · changed since opened").
const segmentPatterns = [
  [/^(saved|downloaded|restored) (\d.*)$/, (_, how, at) => `${at} ${({saved: '저장', downloaded: '다운로드', restored: '복원'})[how]}`],
  [/^changed since (saved|downloaded|opened|restored)(?: (\d.*))?$/, (_, how, at) =>
    `${at ? at + ' ' : ''}${({saved: '저장한', downloaded: '다운로드한', opened: '연', restored: '복원한'})[how]} 뒤 변경됨`],
  [/^changed since (.+), not saved$/, (_, file) => `${file} 이후 변경됨, 저장 안 됨`],
  [/^as opened from (.+)$/, (_, file) => `${file}에서 연 상태`],
  [/^recovered from a copy of (.+)$/, (_, file) => `${file} 사본에서 복구함`],
];
function segment(part) {
  const known = labels.get(part);
  if (known !== undefined) return known;
  for (const [pattern, format] of segmentPatterns) {
    const match = pattern.exec(part);
    if (match) return format(...match);
  }
  return part;
}

const patterns = [
  // The Undo and Redo buttons name a CAD history entry by its English label (workspace-cad-history.mjs).
  [/^(Undo|Redo): (.+)$/, (_, action, label) => koreanLabel(label) === null ? undefined :
    `${action === 'Undo' ? '실행 취소' : '다시 실행'}: ${koreanLabel(label)}`],
  [/^(.+\.) Runs stay in this tab when you switch models; this browser can bring completed runs back after you close it\.$/, (_, description) =>
    korean(description) + ' 모델을 바꿔도 이 탭에 해석 결과가 남습니다. 탭을 닫은 뒤에도 이 브라우저에서 완료된 해석을 복원할 수 있습니다.'],
  [/^Connected to simcase ([\w.-]+) · optical workspace contract (v\d+)$/, (_, version, api) => `simcase ${version}에 연결됨 · 광학 작업 공간 규격 ${api}`],
  [/^Run (\d+) · Temperature( \(surfaces\))?$/, (_, n, surface) => `해석 ${n} · ${surface ? '표면 온도' : '온도'}`],
  [/^Run (\d+) · solved from the current model$/, (_, n) => `해석 ${n} · 현재 모델로 계산한 결과`],
  [/^Run (\d+) is up to date with these inputs\.$/, (_, n) => `해석 ${n}은 현재 입력값으로 계산한 결과입니다.`],
  [/^Show Run (\d+)$/, (_, n) => `해석 ${n} 보기`],
  [/^Run (\d+) · the model changed since; press Run to update$/, (_, n) => `해석 ${n} 이후 모델을 변경했습니다. 실행을 누르면 다시 계산합니다.`],
  [/^No need to run: Run (\d+) already has these results\.$/, (_, n) => `해석 ${n}에 같은 입력의 결과가 있습니다.`],
  [/^Run (\d+) complete: maximum ([\d.eE+-]+ K) (in (.+)|at the (.+) interface)\. Its results belong to that run; editing the model does not change them\.$/, (_, n, temp, place, region, contact) =>
    `해석 ${n} 완료 · 최고 온도 ${temp} (${region ?? contact + ' 경계면'}). 이후 편집해도 이 해석의 기록은 보존됩니다.`],
  [/^([\d.eE+-]+ K) in (.+) at (\(.+\) .+)$/, (_, t, region, point) => `${t} · 영역 ${region} · 위치 ${point}`],
  [/^([\d.eE+-]+ K) at the (.+) interface, (\(.+\) .+)$/, (_, t, contact, point) => `${t} · 경계면 ${contact} · 위치 ${point}`],
  [/^(Heat rate through) (.+)$/, (_, label, selection) => `${selection} 경계의 열전달률`],
  [/^([\d.eE+-]+ W) in (.+)$/, (_, power, region) => `${power} · 영역 ${region}`],
  [/^([\d.eE+-]+ W) \(([\d.eE+-]+) of the summed heat rates\)$/, (_, power, fraction) => `${power} (열전달률 합계 대비 ${fraction})`],
  [/^Mesh: ([\d,]+) nodes, ([\d,]+) tetrahedra \((.+)\)\. (These are the current inputs\.|The inputs have changed since this run\.)$/, (_, nodes, elements, route, status) =>
    `메시 · 절점 ${nodes}개, 사면체 ${elements}개 (${route}). ${status.startsWith('These') ? '현재 입력값으로 계산했습니다.' : '해석 후 입력값이 바뀌었습니다.'}`],
  [/^Probe \((.+)\)$/, (_, unit) => `지점 값 조회 (${unit})`],
  [/^probe ([xyz])$/, (_, axis) => `조회 지점 ${axis} 좌표`],
  [/^([\d.eE+-]+ K) \(surface\)$/, (_, t) => t + ' (표면)'],
  [/^Colours span the surface, (.+?) K\.(?: Hottest point (.+?) K is inside (.+), not on the outer surface\.)?$/, (_, range, max, region) =>
    `표면 온도 색상 범위는 ${range} K입니다.${max ? ' 최고 온도 ' + max + ' K는 ' + region + ' 영역 내부의 값입니다.' : ''}`],
  [/^(.+) must be between (.+)–(.+)\.$/, (_, field, lo, hi) => `${field}의 허용 범위는 ${lo}~${hi}입니다.`],
  [/^(.+) must be (greater|less) than (.+)\.$/, (_, field, direction, limit) => `${field} 값은 ${limit}보다 ${direction === 'greater' ? '커야' : '작아야'} 합니다.`],
  [/^(.+) is not a length unit \(m, mm, um, nm\)\.$/, (_, unit) => `${unit}은 지원하지 않는 길이 단위입니다. m, mm, um, nm 중 하나를 사용하세요.`],
  [/^(.+) is not a number, a quantity, a parameter name or an expression\.$/, (_, value) => `${value}을 해석할 수 없습니다. 숫자, 단위가 있는 값, 매개변수 또는 식을 입력하세요.`],
  [/^(.+) is not a finite number\.$/, (_, value) => `${value}은 유한한 수가 아닙니다.`],
  [/^(\d+) runs?$/, (_, n) => `해석 결과 ${n}개`],
  [/^Run (\d+) \(([AB])\)$/, (_, n, column) => `해석 ${n} (${column})`],
  [/^Hidden: (.+)\. Faces shown where (?:it was are|they were are) interior\.$/, (_, regions) => `숨긴 영역 · ${regions}. 새로 드러난 면은 내부 면입니다.`],
  [/^A 3D component in (.+)\. Feature numbers show the order; a later feature wins where features overlap\.$/, (_, unit) => `길이 단위가 ${unit}인 3D 구성요소입니다. 형상 번호는 생성 순서입니다. 겹치는 공간은 나중에 생성한 형상이 차지합니다.`],
  [/^(Meshing|Solving|Running|Forming geometry|Checking the mesh) · (\d+:\d+)( · taking longer than the estimate)?( · estimate for .*)?$/,
    (_, stage, time, slow, estimate) => `${labels.get(stage)} · ${time}${slow ? ' · 예상 시간 초과' : ''}${estimate ? estimateKorean(estimate) : ''}`],
  [/^Waiting for you to confirm the solve( · estimate for .*)$/, (_, estimate) => `풀이 확인을 기다립니다${estimateKorean(estimate)}`],
  [/^This solve is estimated to take more than 2 minutes; confirm it to solve on the kept mesh, or make mesh\.element_size larger\.$/,
    () => '이 풀이는 2분을 넘을 것으로 추정됩니다. 확인하면 남겨 둔 메시에서 풀고, 아니면 mesh.element_size를 키우세요.'],
  [/^Meshing \(expected about (.+?)\)(.*)$/, (_, time, rest) => `메시 생성 중 (예상 약 ${time})${rest}`],
  [/^(Run failed|Meshing failed): (.+)$/, (_, stage, reason) => (stage === 'Run failed' ? '해석 실패 · ' : '메시 생성 실패 · ') + reason],
  [/^Meshed Component 1 in (.+?): ([\d,]+) nodes, ([\d,]+) tetrahedra, (\d+) regions?\.$/, (_, time, nodes, tet, regions) =>
    `구성요소 1 메시 생성 완료 (${time}) · 절점 ${nodes}개, 사면체 ${tet}개, 영역 ${regions}개`],
  [/^The file will hold (.+) \((\d+) runs?\)\.$/, (_, model, n) => `이 파일에 ${labels.get(model) ?? model} 모델과 해석 결과 ${n}개를 저장합니다.`],
  [/^The file will hold (.+)\.$/, (_, models) => `이 파일에 저장할 모델 · ${modelsKorean(models)}.`],
  [/^Model \/ (.+)$/, (_, node) => '모델 / ' + korean(node)],
  [/^(.+) · not saved to a file · not in browser recovery yet$/, (_, title) =>
    (title === 'Untitled project' ? '제목 없는 프로젝트' : title) + ' · 파일에 저장되지 않음 · 브라우저 복구본 없음'],
  [/^Component (\d+) · 3D · (.+)$/, (_, n, u) => `구성요소 ${n} · 3D · ${u}`],
  // the engine's refusal of a component that meshes through meshloom while meshloom is not installed
  // (geometry_engine3d.need_meshloom), with its plain-box hint and the restart Studio adds (workspace-model3d.mjs)
  [/^component '(.+)': meshing it needs meshloom, which is not installed \(install it with ([^)]*)\)(?:\. This plain box needs no meshloom as one layers feature: (.+)\. Its sides are then named left, right, bottom and top instead of x0, x1, y0 and y1; z0 and z1 keep their names, and the region is named after its material instead of background)?\.?(?: Restart Studio once it is installed\.)?$/,
    (_, c, where, json) => `구성 요소 '${c}': 메시를 만들려면 meshloom이 필요한데 설치되어 있지 않습니다(${where}로 설치).`
      + (json ? ` 이 평범한 상자는 layers 형상 하나로 쓰면 meshloom이 필요 없습니다: ${json}. 그러면 옆면 이름이 x0, x1, y0, y1 대신 left, right, bottom, top이 되고, z0과 z1은 그대로이며, 영역 이름은 background 대신 재료 이름이 됩니다.` : '')
      + ' 설치한 뒤 Studio를 다시 시작하세요.'],
  // a problem in the tree, its component first: "Component 1: <the check's words>"
  [/^Component (\d+): (.+)$/, (_, n, m) => labels.has(m) ? `구성요소 ${n}: ${labels.get(m)}` : undefined],
  [/^problem: (.+)$/, (_, m) => labels.has(m) ? `문제: ${labels.get(m)}` : undefined],
  // the mesh node's element size in the tree ("size 0.1 m")
  [/^size (\d[\d.e+-]* (?:m|mm|µm|nm))$/, (_, v) => `크기 ${v}`],
  [/^(\d+) (Box|Layers|Cylinder|Sphere|Extrude) (.+)$/, (_, n, type, name) => `${n} ${labels.get(type)} ${name}`],
  [/^(Fixed temperature|Heat source|Fixed potential|Ground|Mesh|Study) (\d+)$/, (_, type, n) => `${labels.get(type)} ${n}`],
  [/^(\d+) regions? · (\d+) faces?(: the faces are listed under the view\.)?$/, (_, r, f, note) =>
    `영역 ${r}개 · 면 ${f}개${note ? '. 3D 보기 아래에서 면 목록을 확인하세요.' : ''}`],
  [/^(\d+) features? in (.+)\. Add feature:$/, (_, n, u) => `형상 ${n}개 · 길이 단위 ${u}. 추가할 형상을 선택하세요.`],
  [/^Lengths in (.+)\. A face's names say which surface of which feature it lies on\.$/, (_, u) =>
    `길이 단위는 ${u}입니다. 면 이름은 해당 면이 어느 형상의 어떤 표면에 속하는지 나타냅니다.`],
  [/^Lengths in (.+); a number, a quantity, a parameter or an expression\.$/, (_, u) =>
    `길이 단위는 ${u}입니다. 숫자, 단위가 있는 값, 매개변수 또는 식을 입력하세요.`],
  [/^layer (\d+) (name|thickness|material)$/, (_, n, field) => `${n}층 ${({name:'이름', thickness:'두께', material:'재료'})[field]}`],
  [/^Remove layer (.+)$/, (_, name) => `층 제거 · ${name}`],
  [/^covered in part by (.+)$/, (_, f) => `${f} 형상과 일부 겹침`],
  [/^(.+) \(covered in part by (.+)\)$/, (_, info, f) => `${info} (${f} 형상과 일부 겹침)`],
  [/^length · (.+)$/, (_, note) => '길이 · ' + note],
  [/^used by (\d+)$/, (_, n) => `${n}곳에서 사용`],
  [/^value of (.+)$/, (_, n) => `${n} 값`],
  [/^(?:size (.+?) · )?Estimate ([\d,]+) tetrahedra · about (.+)$/, (_, size, n, time) =>
    `${size ? '요소 크기 ' + size + ' · ' : ''}예상 사면체 ${n}개 · 약 ${time}`],
  [/^([Ff])ace (\d+)([ :·].*)?$/, (_, c, n, rest='') => `면 ${n}${rest}`],
  [/^also selects (face \d+(?:, face \d+)*)$/, (_, faces) => faces.replaceAll('face ', '면 ') + '도 선택'],
  [/^area (.+?) · (interior|exterior) · sides (.+)$/, (_, a, kind, sides) =>
    `면적 ${a} · ${kind === 'interior' ? '내부 면' : '외부 면'} · 인접 영역 ${sides}`],
  [/^Interior face: hide (.+), the region above it, with Regions in the view toolbar to see it\.$/, (_, region) =>
    `내부 면입니다. 보기 도구의 영역 메뉴에서 위쪽 영역 ${region}을 숨기면 이 면이 보입니다.`],
  [/^Selection (.+)$/, (_, n) => `선택 집합 ${n}`],
  [/^Up to (\d+) runs are kept with the model and saved with it\.$/, (_, n) => `모델과 함께 해석 결과를 최대 ${n}개 저장합니다.`],
  [/^(.+) added to this project; the other models stay as they were\. Nothing was computed\.$/, (_, title) =>
    `${labels.get(title) ?? title} 모델을 프로젝트에 추가했습니다. 아직 계산을 실행하지 않았습니다.`],
  [/^Conditions: (.+) at (.+); heat source (.+) in (.+); every other outer face insulated\.$/, (_, face, t, q, region) =>
    `경계 ${face}의 고정 온도 ${t} · ${region}의 열원 ${q} · 나머지 외부 면은 단열`],
  [/^Fixed temperature (.+) on (.+)\.$/, (_, t, face) => `경계 ${face}에 고정 온도 ${t}를 적용했습니다.`],
  [/^(.+) deleted(?:, and its (?:mesh control|(\d+) mesh controls) with it)?; Undo restores (?:both|them all)\.(?: The other (?:mesh control went|(\d+) mesh controls went) too: a component that holds only a layers feature takes no mesh control\.)?(?: (One|\d+) mesh controls? stays? for the other parts selected with it\.)?$/,
   (whole, n, own, rest, cut) => {
     const mine = /, and its mesh control with it/.test(whole) ? 1 : own ? +own : 0;
     const others = / The other mesh control went/.test(whole) ? 1 : rest ? +rest : 0;
     const stay = cut === 'One' ? 1 : cut ? +cut : 0;
     return `${n}을 삭제했습니다${mine ? `. 그 피처를 고르는 메시 제어 ${mine}개도 함께 삭제했습니다` : ''}${others ? `. 남은 메시 제어 ${others}개도 삭제했습니다: layers 피처 하나만 있는 구성 요소는 메시 제어를 받지 않습니다` : ''}${stay ? `. 메시 제어 ${stay}개는 함께 고른 다른 부분에 남습니다` : ''}. 실행 취소로 모두 복원할 수 있습니다.`;
   }],
  [/^(.+) deleted; Undo restores it\.$/, (_, n) => `${n}을 삭제했습니다. 실행 취소로 복원할 수 있습니다.`],
  [/^Opened project (.+) \((.+?)\): (.+)\. Results were read from the file, not recomputed; nothing was run\.$/, (_, name, file, models) =>
    `프로젝트 열기 · ${name} (${file}) · ${modelsKorean(models)}. 결과는 파일에서 읽었으며 다시 계산하지 않았습니다.`],
  [/^(?:Project file (.+) sent to your browser's Downloads|Saved (.+) to (.+)|Downloaded (.+) again): (.+?)\.(?: (.*))?$/, (_, down, name, to, again, models, rest) =>
    (down ? `프로젝트 파일을 브라우저의 다운로드 폴더로 보냈습니다 · ${down}` : to ? `저장 완료 · ${name} → ${to}` : `다시 다운로드 · ${again}`) +
    ` · ${modelsKorean(models)}.` + (rest ? ' ' + korean(rest) : '')],
  [/^Session open failed: (.+?)(?: (Current inputs and results kept\.|The current model and its runs are kept\.|Current inputs kept\.))?$/, (_, reason, kept) =>
    `세션을 열지 못했습니다: ${korean(reason)}${kept ? ' ' + labels.get(kept) : ''}`],
  [/^Project not opened: (.+?) The current project is unchanged\.$/, (_, reason) =>
    `프로젝트를 열지 않았습니다: ${korean(reason)} 현재 프로젝트는 그대로입니다.`],
  [/^Browser recovery could not be opened: (.+)$/, (_, reason) => `브라우저 복구본을 열 수 없습니다: ${korean(reason)}`],
  [/^Opened (.+): the 3D model, checked again by the server; nothing was run\.$/, (_, name) =>
    `${name}을(를) 열었습니다: 3D 모델을 서버에서 다시 확인했고, 아무것도 실행하지 않았습니다.`],
  [/^(?:Run \d+ has a different mesh: [\d,]+ tetrahedra \(this run [\d,]+\)\.\s*)+$/, text =>
    text.replace(/Run (\d+) has a different mesh: ([\d,]+) tetrahedra \(this run ([\d,]+)\)\./g,
      (_, n, other, own) => `결과 ${n}의 메시가 다릅니다: 사면체 ${other}개 (이 결과 ${own}개).`)],
  [/^(.+) from (.+) \(blue\) to (.+) \(red\)$/, (_, title, lo, hi) => `${labels.get(title) ?? title} · ${lo}(파랑) ~ ${hi}(빨강)`],
  // An extrude's summary in the model tree (extrudeSummary): "polygon, 6 vertices · z 0–32.48 mm", "rectangle 20 × 10".
  [/^(rectangle|trapezoid|polygon|circle)(?:, (\d+) vertices)?((?: [^·]+)?)((?: · z .+)?)$/, (_, shape, n, size, z) =>
    ({rectangle: '직사각형', trapezoid: '사다리꼴', polygon: '다각형', circle: '원'})[shape] + (n ? `, 꼭짓점 ${n}개` : '') + size + z],
  // Last: a header or footer of " · " parts, each translated on its own; names and file names stay as written.
  [/^[^\n]+ · [^\n]+$/, text => text.split(' · ').map(segment).join(' · ')],
];

/** 3D flow: " · estimate for N tetrahedra: about A–B s|min and up to M MB (note[; more Newton steps take longer])". */
function estimateKorean(text) {
  const e = /^ · estimate for ([\d,]+) edges: about (.+?) and up to ([\d.]+) GiB \(estimate from runs measured on one machine\)$/.exec(text);
  if (e) {                                  // moving conductors: the bound and the estimate are in edges
    const span = e[2].replace(/ min\b/g, '분').replace(/ s\b/g, '초');
    return ` · 변 ${e[1]}개의 추정: 약 ${span}, 최대 ${e[3]} GiB (한 컴퓨터에서 잰 실행으로 낸 추정)`;
  }
  const m = /^ · estimate for ([\d,]+) tetrahedra: about (.+?) and up to ([\d,]+) MB \(estimate from runs measured on one machine(; more Newton steps take longer)?\)$/.exec(text);
  if (!m) return text;
  const span = m[2].replace(/ min\b/g, '분').replace(/ s\b/g, '초').replace(/(\d+)–(\d+)(분|초)/, '$1–$2$3');
  return ` · 사면체 ${m[1]}개의 추정: 약 ${span}, 최대 ${m[3]} MB (한 컴퓨터에서 잰 실행으로 낸 추정${m[4] ? '; 뉴턴 반복이 많으면 더 걸림' : ''})`;
}

// Sentences with a {name} in them that only one page writes (addWords) are read on that page alone: elsewhere they would
// put Korean into part of another page's English. The language switch says which page is shown.
let shownPage = null;
export function showPageWords(page) { shownPage = page ?? null; }

export function korean(source, page = shownPage) {
  const key = source.trim();
  let translation = labels.get(key);
  if (translation === undefined) {
    for (const [pattern, format, only] of patterns) {
      if (only && only !== page) continue;
      const match = pattern.exec(key);
      if (match) {
        translation = format(...match);
        break;
      }
    }
  }
  return translation === undefined ? source : source.replace(key, () => translation);
}

/** Teach the language switch a page module's words: {key: English} and {key: Korean} with the same keys. A {name} stands
 * for any text and is carried over; a text that already has its Korean keeps it. Texts with a {name} belong to `page` and
 * are read there only; a text without one is the same words on every page. */
export function addWords(en, ko, page) {
  for (const [key, text] of Object.entries(en)) {
    const names = [...text.matchAll(/\{(\w+)\}/g)].map(m => m[1]);
    if (!names.length) { if (!labels.has(text)) labels.set(text, ko[key]); continue; }
    const escaped = text.split(/\{\w+\}/).map(part => part.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'));
    patterns.push([new RegExp(`^${escaped.join('(.+?)')}$`), (_, ...found) =>
      ko[key].replace(/\{(\w+)\}/g, (_match, name) => { const value = found[names.indexOf(name)]; return labels.get(value) ?? value; }), page]);
  }
}

// ---- CAD version 5 refusals and sketch diagnostics ------------------------------------------------
// Both languages are written from the refusal's stable code, its params and its path (contract
// cad_document_v5.md sections 5 and 11), never from the worker's English sentence. Each function
// returns {en, ko}; Studio shows en and gives ko to the language switch (cadText below).

const list = ids => ids.join(', ');
// The subject particle after a Korean word: 이 after a final consonant, 가 after a vowel.
const subject = word => {
  const c = String(word).trim().at(-1)?.charCodeAt(0) ?? 0;
  return c >= 0xac00 && c <= 0xd7a3 && (c - 0xac00) % 28 ? '이' : '가';
};
/** The command or workplane a JSON pointer names, as "extrude2" or "workplane wp4", or null. */
export function cadPathSubject(doc, path) {
  // version 10: a study, and a run request's /study
  const study = /^\/studies\/(\d+)/.exec(path ?? '');
  if (study) {
    const entry = doc?.studies?.[Number(study[1])], n = Number(study[1]) + 1;
    const it = entry?.id ? {en: `study ${entry.id}${entry.name ? ' (' + entry.name + ')' : ''}`, ko: `스터디 ${entry.id}${entry.name ? '(' + entry.name + ')' : ''}`} : {en: `study ${n}`, ko: `스터디 ${n}`};
    // version 14: the coupling of a joule or thermo-structural study, or one of its fields (section 5)
    const coupling = /^\/studies\/\d+\/coupling(?:\/(\w+))?$/.exec(path ?? '');
    if (coupling) {
      const field = COUPLING_FIELDS[coupling[1]];
      return field ? {en: `the ${field[0]} of the coupling of ${it.en}`, ko: `${it.ko} 연성의 ${field[1]}`} : {en: `the coupling of ${it.en}`, ko: `${it.ko}의 연성`};
    }
    // version 15: a study's mesh settings, or one of them (cad_document_v15.md section 5)
    const mesh = /^\/studies\/\d+\/(mesh|electric_mesh|heat_mesh)(?:\/(\w+))?$/.exec(path ?? '');
    if (mesh) {
      const [me, mk] = MESH_KEYS[mesh[1]], field = MESH_FIELDS[mesh[2]];
      return field ? {en: `the ${field[0]} of the ${me} of ${it.en}`, ko: `${it.ko} ${mk}의 ${field[1]}`} : {en: `the ${me} of ${it.en}`, ko: `${it.ko}의 ${mk}`};
    }
    return it;
  }
  if (path === '/study') return {en: 'the study of the run', ko: '실행할 스터디'};
  // version 13: an instance, an assembly constraint, a part definition
  const asm = /^\/(instances|constraints|parts)\/(\d+)/.exec(path ?? '');
  if (asm) {
    const entry = doc?.[asm[1]]?.[Number(asm[2])], n = Number(asm[2]) + 1;
    const [en, ko] = {instances: ['instance', '인스턴스'], constraints: ['assembly constraint', '조립 구속'], parts: ['part', '부품']}[asm[1]];
    const nm = entry?.name ? [` (${entry.name})`, `(${entry.name})`] : ['', ''];
    return entry?.id ? {en: `${en} ${entry.id}${nm[0]}`, ko: `${ko} ${entry.id}${nm[1]}`} : {en: `${en} ${n}`, ko: `${ko} ${n}`};
  }
  const v6 = /^\/(materials|bodies|interfaces|conditions)\/(\d+)/.exec(path ?? '');
  if (v6) {
    const entry = doc?.[v6[1]]?.[Number(v6[2])], n = Number(v6[2]) + 1;
    // version 14: a point of a temperature table (section 4): /materials/<i>/<property>[/kelvin|values/<k>]
    const table = v6[1] === 'materials' && /^\/materials\/\d+\/(\w+)(?:\/(kelvin|values)(?:\/(\d+))?)?$/.exec(path ?? '');
    if (table && TABLE_PROPERTIES.includes(table[1])) {
      const m = entry?.id ? [`material ${entry.id}${entry.name ? ' (' + entry.name + ')' : ''}`, `재료 ${entry.id}${entry.name ? '(' + entry.name + ')' : ''}`] : [`material ${n}`, `재료 ${n}`];
      const [pe, pk] = PROPERTIES[table[1]];
      if (table[3] === undefined) return {en: `the ${pe} of ${m[0]}`, ko: `${m[1]}의 ${pk}`};
      const k = Number(table[3]) + 1, what = table[2] === 'kelvin' ? ['temperature', '온도'] : ['value', '값'];
      return {en: `the ${what[0]} of point ${k} of the ${pe} table of ${m[0]}`, ko: `${m[1]}의 ${pk} 표 ${k}번째 점의 ${what[1]}`};
    }
    if (v6[1] === 'materials') return entry?.id ? {en: `material ${entry.id}${entry.name ? ' (' + entry.name + ')' : ''}`, ko: `재료 ${entry.id}${entry.name ? '(' + entry.name + ')' : ''}`} : {en: `material ${n}`, ko: `재료 ${n}`};
    if (v6[1] === 'bodies') return entry?.body ? {en: `the settings of ${entry.body}`, ko: `${entry.body}의 설정`} : {en: `body entry ${n}`, ko: `바디 항목 ${n}`};
    if (v6[1] === 'interfaces') return entry?.bodies ? {en: `the interface of ${entry.bodies.join(' and ')}`, ko: `${entry.bodies.join('·')} 경계면`} : {en: `interface ${n}`, ko: `경계면 ${n}`};
    return entry?.id ? {en: `condition ${entry.id}`, ko: `조건 ${entry.id}`} : {en: `condition ${n}`, ko: `조건 ${n}`};
  }
  const file = /^\/files\/(\d+)/.exec(path ?? '');
  if (file) {
    const entry = doc?.files?.[Number(file[1])];
    return entry?.id ? {en: `file ${entry.id}${entry.name ? ' (' + entry.name + ')' : ''}`, ko: `파일 ${entry.id}${entry.name ? '(' + entry.name + ')' : ''}`}
      : {en: `file ${Number(file[1]) + 1}`, ko: `파일 ${Number(file[1]) + 1}`};
  }
  // version 7: an edge entry of a fillet or a chamfer
  const edge = /^\/commands\/(\d+)\/edges\/(\d+)/.exec(path ?? '');
  if (edge) {
    const c = doc?.commands?.[Number(edge[1])], e = c?.edges?.[Number(edge[2])];
    if (c?.id && e?.id) return {en: `edge ${e.id} of ${c.id}`, ko: `${c.id}의 모서리 ${e.id}`};
  }
  // version 8: a face of a draft or a shell, and the planes, directions and axes of section 3
  const v8 = /^\/commands\/(\d+)\/(faces|open)\/(\d+)$/.exec(path ?? '');
  if (v8) {
    const c = doc?.commands?.[Number(v8[1])], f = c?.[v8[2]]?.[Number(v8[3])];
    if (c?.id && f) return v8[2] === 'open' ? {en: `open face ${f} of ${c.id}`, ko: `${c.id}의 열린 면 ${f}`}
      : {en: `face ${f} of ${c.id}`, ko: `${c.id}의 면 ${f}`};
  }
  // version 9: a sweep's path or profile, a loft's section
  const v9 = /^\/commands\/(\d+)\/(path|sketch|sections\/(\d+))(\/|$)/.exec(path ?? '');
  if (v9) {
    const c = doc?.commands?.[Number(v9[1])];
    if (c?.id && (c.op === 'sweep' || c.op === 'loft')) {
      if (v9[3] !== undefined) {
        const s = c.sections?.[Number(v9[3])]?.sketch;
        return {en: `section ${Number(v9[3]) + 1}${s ? ' (' + s + ')' : ''} of ${c.id}`, ko: `${c.id}의 단면 ${Number(v9[3]) + 1}${s ? '(' + s + ')' : ''}`};
      }
      if (v9[2] === 'path') return c.path?.sketch ? {en: `the path ${c.path.sketch} of ${c.id}`, ko: `${c.id}의 경로 ${c.path.sketch}`}
        : {en: `the helix of ${c.id}`, ko: `${c.id}의 나선`};
      return {en: `the profile ${c.sketch ?? ''} of ${c.id}`.replace(/ {2,}/g, ' '), ko: `${c.id}의 단면 스케치 ${c.sketch ?? ''}`.trim()};
    }
  }
  const v8plane = /^\/commands\/(\d+)\/(direction|axis|plane|neutral)(\/|$)/.exec(path ?? '');
  if (v8plane) {
    const c = doc?.commands?.[Number(v8plane[1])];
    const word = {direction: ['the direction', '방향'], axis: ['the axis', '축'], plane: ['the mirror plane', '대칭 평면'], neutral: ['the neutral plane', '중립 평면']}[v8plane[2]];
    if (c?.id) return {en: `${word[0]} of ${c.id}`, ko: `${c.id}의 ${word[1]}`};
  }
  const m = /^\/(commands|workplanes)\/(\d+)/.exec(path ?? '');
  if (!m) return null;
  const item = doc?.[m[1]]?.[Number(m[2])];
  if (m[1] === 'workplanes') return {en: `workplane ${item?.id ?? '#' + m[2]}`, ko: `작업 평면 ${item?.id ?? '#' + m[2]}`};
  if (item?.op === 'split_side') return {en: `the split of ${item.line}`, ko: `${item.line} 분할`};
  if (!item?.id) return {en: `command ${Number(m[2]) + 1}`, ko: `명령 ${Number(m[2]) + 1}`};
  return item.op === 'sketch' ? {en: `sketch ${item.id}`, ko: `스케치 ${item.id}`} : {en: `feature ${item.id}`, ko: `형상 ${item.id}`};
}
const capital = text => text[0].toUpperCase() + text.slice(1);

/** The explanation of one sketch's diagnostics: {sketch, degrees_of_freedom, free, conflicting, redundant}. */
export function cadDiagnostics(d) {
  const dof = d.degrees_of_freedom ?? 0, free = d.free ?? [], conflicting = d.conflicting ?? [], redundant = d.redundant ?? [];
  const name = d.sketch ? `Sketch ${d.sketch}` : 'The sketch', kname = d.sketch ? `스케치 ${d.sketch}` : '스케치';
  if (!dof && !free.length && !conflicting.length && !redundant.length)
    return {en: `${name} is fully constrained.`, ko: `${kname}는 완전히 구속되었습니다.`};
  const en = [], ko = [];
  if (dof || free.length) {
    en.push(`${dof} degree${dof === 1 ? '' : 's'} of freedom left` + (free.length ? `; not yet fixed: ${list(free)}` : '') + '. Add a dimension or a constraint.');
    ko.push(`자유도가 ${dof}개 남았습니다` + (free.length ? ` · 아직 정해지지 않은 항목: ${list(free)}` : '') + '. 치수나 구속을 추가하세요.');
  } else {
    en.push('No degrees of freedom left.');ko.push('남은 자유도가 없습니다.');
  }
  if (conflicting.length) {
    en.push(`Conflicting: ${list(conflicting)}; ${conflicting.length === 1 ? 'it cannot hold' : 'they cannot hold'} together with the constraints before ${conflicting.length === 1 ? 'it' : 'them'}. Remove ${conflicting.length === 1 ? 'it' : 'them'} or change the value.`);
    ko.push(`충돌하는 구속: ${list(conflicting)} · 앞선 구속과 함께 성립할 수 없습니다. 삭제하거나 값을 바꾸세요.`);
  }
  if (redundant.length) {
    en.push(`Redundant: ${list(redundant)}; the constraints before ${redundant.length === 1 ? 'it already imply it' : 'them already imply them'}. Remove ${redundant.length === 1 ? 'it' : 'them'}.`);
    ko.push(`중복된 구속: ${list(redundant)} · 앞선 구속으로 이미 정해집니다. 삭제하세요.`);
  }
  return {en: `${name}: ${en.join(' ')}`, ko: `${kname}: ${ko.join(' ')}`};
}

const REASONS = {
  empty: ['the result would be empty', '결과가 비게 됩니다'],
  disconnected: ['the result would fall into several pieces', '결과가 여러 조각으로 나뉩니다'],
  apart: ['the tool does not meet the body', '도구가 바디와 만나지 않습니다'],
  kernel: ['the geometry kernel could not compute it', '형상 커널이 계산하지 못했습니다'],
  history: ['the kernel gave no exact face history for this step', '커널이 이 단계의 정확한 면 이력을 주지 않았습니다'],
};
// The words of a condition kind (cad_document_v6.md section 6).
export const CONDITION_KINDS = Object.freeze({
  fixed_temperature: ['fixed temperature', '고정 온도'], convection: ['convection', '대류'],
  heat_flux: ['heat flux', '열유속'], mesh_size: ['mesh size', '메시 크기'],
});
// version 10 (cad_document_v10.md section 6): the kinds of the electric category, apart from the
// version 6 kinds so that a version 6 model offers none of them
export const ELECTRIC_KINDS = Object.freeze({potential: ['potential', '전위']});
// version 11 (cad_document_v11.md section 6): the structural kinds, supports then loads
export const STRUCTURAL_KINDS = Object.freeze({
  fixed: ['fixed support', '고정 지지'], displacement: ['prescribed displacement', '변위 지정'], symmetry: ['symmetry', '대칭'],
  pressure: ['pressure', '압력'], force: ['force', '힘'],
});
const kindWords = kind => CONDITION_KINDS[kind] ?? ELECTRIC_KINDS[kind] ?? STRUCTURAL_KINDS[kind] ?? [String(kind ?? 'condition'), String(kind ?? '조건')];
// The physical fields of version 6 section 3, by the last key of a path: words and range.
const FIELDS = {
  thermal_conductivity: ['thermal conductivity', '열전도율', '(0, 100,000] W/(m·K)', '0 초과 100,000 이하 W/(m·K)'],
  heat_source_density: ['heat source density', '열원 밀도', '0–10¹² W/m³', '0~10¹² W/m³'],
  coefficient: ['convection coefficient', '대류 계수', '(0, 1,000,000] W/(m²·K)', '0 초과 1,000,000 이하 W/(m²·K)'],
  ambient_kelvin: ['ambient temperature', '주변 온도', '1–2,000 K', '1~2,000 K'],
  kelvin: ['temperature', '온도', '1–2,000 K', '1~2,000 K'],
  flux: ['heat flux', '열유속', '−10⁹ to 10⁹ W/m²', '−10⁹~10⁹ W/m²'],
  mesh_size: ['mesh size', '메시 크기', '0.00001–1,000,000 mm', '0.00001~1,000,000 mm'],
  size: ['mesh size', '메시 크기', '0.00001–1,000,000 mm', '0.00001~1,000,000 mm'],
  // version 10 (cad_document_v10.md section 3)
  density: ['density', '밀도', '(0, 100,000] kg/m³', '0 초과 100,000 이하 kg/m³'],
  specific_heat: ['specific heat', '비열', '(0, 100,000] J/(kg·K)', '0 초과 100,000 이하 J/(kg·K)'],
  electrical_conductivity: ['electrical conductivity', '전기 전도율', '(0, 10⁹] S/m', '0 초과 10⁹ 이하 S/m'],
  volts: ['potential', '전위', '−10⁶ to 10⁶ V', '−10⁶~10⁶ V'],
  initial_kelvin: ['initial temperature', '초기 온도', '1–2,000 K', '1~2,000 K'],
  end_s: ['end time', '끝 시각', '10⁻⁶ to 10⁹ s', '10⁻⁶~10⁹ s'],
  steps: ['number of time steps', '시간 단계 수', 'a whole number from 1 to 10,000', '1~10,000의 정수'],
  save_every: ['saving interval', '저장 간격', 'a whole number from 1 to the number of steps, saving at most 201 times', '1부터 시간 단계 수까지의 정수이며 저장 시각은 201개까지'],
  // version 11 (cad_document_v11.md section 3)
  young_modulus: ["Young's modulus", '영률', '(0, 10¹³] Pa', '0 초과 10¹³ 이하 Pa'],
  poisson_ratio: ["Poisson's ratio", '푸아송 비', '[0, 0.5)', '0 이상 0.5 미만'],
  thermal_expansion: ['thermal expansion coefficient', '열팽창 계수', '−10⁻⁴ to 10⁻³ 1/K', '−10⁻⁴~10⁻³ 1/K'],
  reference_kelvin: ['stress-free temperature', '무응력 온도', '1–2,000 K', '1~2,000 K'],
  dx: ['x displacement', 'x 변위', 'at most 1,000,000 mm in size', '크기 1,000,000 mm 이하'],
  dy: ['y displacement', 'y 변위', 'at most 1,000,000 mm in size', '크기 1,000,000 mm 이하'],
  dz: ['z displacement', 'z 변위', 'at most 1,000,000 mm in size', '크기 1,000,000 mm 이하'],
  pa: ['pressure', '압력', '−10¹⁰ to 10¹⁰ Pa', '−10¹⁰~10¹⁰ Pa'],
  fx: ['x force', 'x 방향 힘', '−10⁹ to 10⁹ N', '−10⁹~10⁹ N'],
  fy: ['y force', 'y 방향 힘', '−10⁹ to 10⁹ N', '−10⁹~10⁹ N'],
  fz: ['z force', 'z 방향 힘', '−10⁹ to 10⁹ N', '−10⁹~10⁹ N'],
  // version 17 (cad_document_v17.md section 2)
  count: ['number of modes', '모드 개수', 'a whole number from 1 to 40', '1~40의 정수'],
  // version 17 (cad_document_v17.md section 17.6)
  yield_strength: ['yield strength', '항복 강도', '(0, 10¹⁰] Pa', '0 초과 10¹⁰ 이하 Pa'],
};
// version 10 (cad_document_v10.md section 4): the words of a material property
const PROPERTIES = {density: ['density', '밀도'], specific_heat: ['specific heat', '비열'], electrical_conductivity: ['electrical conductivity', '전기 전도율'],
  // version 11 (cad_document_v11.md section 4)
  young_modulus: ["Young's modulus", '영률'], poisson_ratio: ["Poisson's ratio", '푸아송 비'], thermal_expansion: ['thermal expansion coefficient', '열팽창 계수'],
  // version 17 (cad_document_v17.md section 17.6)
  yield_strength: ['yield strength', '항복 강도']};
// version 14 (cad_document_v14.md sections 3 to 5): the properties that take a temperature table, with the
// range of their values, and the fields of a study's coupling with theirs
export const TABLE_PROPERTIES = ['electrical_conductivity', 'young_modulus', 'thermal_expansion'];
const TABLE_RANGES = {electrical_conductivity: ['above 0 and at most 1e9 S/m', '0 초과 1e9 S/m 이하'], young_modulus: ['above 0 and at most 1e13 Pa', '0 초과 1e13 Pa 이하'],
  thermal_expansion: ['from −1e-4 to 1e-3 1/K', '−1e-4~1e-3 1/K']};
const COUPLING_FIELDS = {tolerance_k: ['temperature tolerance', '온도 허용 오차', 'from 1e-12 to 1 K', '1e-12~1 K', 'a number'],
  iterations: ['iteration limit', '반복 한도', 'a whole number from 1 to 200', '1~200의 정수', 'a whole number'],
  relaxation: ['relaxation', '완화 계수', 'above 0 and at most 1', '0 초과 1 이하', 'a number'],
  thermoelastic: ['thermoelastic heat', '열탄성 발열', 'on or off', '켜기 또는 끄기', 'on or off (true or false)']};
// version 15 (cad_document_v15.md sections 5 and 9): a study's mesh settings, their fields, and the parts of a
// run whose fields move between meshes, with the field each moves
const MESH_KEYS = {mesh: ['mesh', '메시'], electric_mesh: ['electric mesh', '전기 메시'], heat_mesh: ['heat mesh', '열 메시']};
const MESH_FIELDS = {h_mm: ['element size', '요소 크기'], curve_tolerance_mm: ['curve tolerance', '곡선 허용 오차']};
const MESH_PARTS = {electric: ['electric', '전기'], heat: ['heat', '열'], structure: ['structure', '구조']};
const TRANSFER_FIELDS = {'heat>structure': ['temperature', '온도'], 'heat>electric': ['temperature', '온도'],
  'electric>heat': ['Joule heat', '줄 발열'], 'structure>heat': ['thermoelastic heat', '열탄성 발열']};
// version 11 (cad_document_v11.md section 9): a rigid motion that supports leave free, as params.free
// gives it: a translation along an axis, a rotation about a line parallel to an axis, or another
// combination. The rotation's point is shown in mm, to three significant digits.
const mm = x => Number(Number(x).toPrecision(3)).toString();
function freeMotion(m = {}) {
  const axis = ['x', 'y', 'z'].includes(m.axis) ? m.axis : null;
  if (m.kind === 'translation' && axis) return [`moving along ${axis}`, `${axis} 방향 이동`];
  if (m.kind === 'rotation' && axis) {
    const at = Array.isArray(m.point_mm) && m.point_mm.length === 3 && m.point_mm.every(Number.isFinite) ? `(${m.point_mm.map(mm).join(', ')}) mm` : null;
    return [`turning about the ${axis} axis${at ? ` through ${at}` : ''}`, `${at ? `${at}를 지나는 ` : ''}${axis}축 둘레 회전`];
  }
  return ['a combined turning and moving', '회전과 이동이 섞인 움직임'];
}
// version 17 section 11 (contact): a body as the page names it (an assembly's instance name before its ID, as
// cadBodyName does), a contact tag "~a|b" or a pair [a, b] as "a · b", and the free motions of a contact refusal,
// {moves: [{bodies, motion}]} per entry, each group with its bodies and its own motion as version 11 words it
const shownBody = (doc, id) => {
  const q = /^([^:/]+):/.exec(String(id));
  const name = q && doc?.kind === 'assembly' ? (doc.instances ?? []).find(i => i.id === q[1])?.name : null;
  return name ? `${name} (${id})` : String(id);
};
const shownBodies = (doc, ids) => (ids ?? []).map(b => shownBody(doc, b));
const andList = xs => xs.length < 2 ? xs.join('') : `${xs.slice(0, -1).join(', ')} and ${xs.at(-1)}`;
const pairText = (doc, p) => (Array.isArray(p) ? p : String(p ?? '').replace(/^~/, '').split('|')).map(b => shownBody(doc, b)).join(' · ');
const ordinalEn = k => `${k}${k % 100 >= 11 && k % 100 <= 13 ? 'th' : ({1: 'st', 2: 'nd', 3: 'rd'})[k % 10] ?? 'th'}`;
const contactMotions = (doc, free) => {
  // a single body moving in every entry is named once, before the motions, not in each
  const alone = new Set((free ?? []).flatMap(e => (e?.moves ?? []).flatMap(m => m?.bodies ?? []))).size === 1;
  const entries = (free ?? []).map(e => (e?.moves ?? []).map(m => {
    const [en, ko] = freeMotion(m?.motion), names = shownBodies(doc, m?.bodies);
    return alone ? [en, ko] : [`${andList(names)} ${en}`, `${names.join(', ')} ${ko}`];
  }));
  return [entries.map(e => e.map(x => x[0]).join(' together with ')).join('; '), entries.map(e => e.map(x => x[1]).join(' 및 ')).join('; ')];
};
// version 17 section 11.6: the motion of a contact_lifts refusal keeps its sense, {kind: 'other', rotation, translation_mm}
// per group about its centroid (centroid_mm). Worded only when plain: a translation along one axis with its sign, or a
// turning about a line along one axis, through the point c + ω × v / |ω|² on it nearest the centroid c (v the
// centroid's translation); anything mixed is not worded ([]).
const SMALL = 1e-6;
const signedAxis = v => {
  const big = Math.max(...v.map(Math.abs)), i = v.findIndex(x => Math.abs(x) === big);
  return big > 0 && v.every((x, k) => k === i || Math.abs(x) <= SMALL * big) ? `${v[i] > 0 ? '+' : '−'}${'xyz'[i]}` : null;
};
function liftMotion(m = {}) {
  const w = m.rotation, t = m.translation_mm, three = a => Array.isArray(a) && a.length === 3 && a.every(Number.isFinite);
  if (m.kind !== 'other' || !three(w) || !three(t)) return null;
  const wn = Math.hypot(...w), tn = Math.hypot(...t);
  if (wn <= SMALL * Math.max(tn, 1)) {
    const a = signedAxis(t); if (!a) return null;
    const up = {'+z': ['upward, ', '위쪽, '], '−z': ['downward, ', '아래쪽, ']}[a] ?? ['', ''];
    return [`${up[0]}along ${a}`, `${up[1]}${a} 방향`];
  }
  // a turning about a line: no translation along the axis
  const a = signedAxis(w); if (!a || Math.abs(w[0] * t[0] + w[1] * t[1] + w[2] * t[2]) > SMALL * wn * Math.max(tn, 1)) return null;
  const c = m.centroid_mm, cross = [w[1] * t[2] - w[2] * t[1], w[2] * t[0] - w[0] * t[2], w[0] * t[1] - w[1] * t[0]];
  // a coordinate at rounding against the model reads as 0
  const point = three(c) ? c.map((x, k) => x + cross[k] / (wn * wn)) : null, size = point ? Math.max(...point.map(Math.abs), 1) : 1;
  const at = point ? `(${point.map(x => mm(Math.abs(x) <= 1e-9 * size ? 0 : x)).join(', ')}) mm` : null;
  return [`turning about a line along ${a}${at ? ` through ${at}` : ''}`, `${at ? `${at}를 지나는 ` : ''}${a} 방향 선을 축으로 회전`];
}
const liftMotions = (doc, free) => {
  const alone = new Set((free ?? []).flatMap(e => (e?.moves ?? []).flatMap(m => m?.bodies ?? []))).size === 1;
  const moves = (free ?? []).flatMap(e => e?.moves ?? []), words = moves.map(m => [liftMotion(m?.motion), shownBodies(doc, m?.bodies)]);
  if (!words.length || words.some(([w]) => !w)) return ['', ''];
  return [words.map(([w, n]) => alone ? w[0] : `${andList(n)} ${w[0]}`).join(' together with '), words.map(([w, n]) => alone ? w[1] : `${n.join(', ')} ${w[1]}`).join(' 및 ')];
};
/** The words of a CAD_STRUCTURE refusal about contact (version 17 section 11.9), [en, ko], or null for another reason. */
/**
 * The words of a buckling study's refusal (cad_document_v17.md section 17.8), [en, ko], or null for another reason. Each
 * says what happened in plain words and what to do; the factor is the number the study's loads are multiplied by.
 */
function bucklingRefusal(p) {
  const n = x => Number(x).toLocaleString('en-US', { maximumSignificantDigits: 3 }), nk = x => Number(x).toLocaleString('ko-KR', { maximumSignificantDigits: 3 });
  switch (p.reason) {
    case 'buckling_order':
      return ['Buckling is solved with second-order elements only: first-order elements are far too stiff in bending, so their buckling loads are too high, by 4 % to more than four times on slender and thin parts. Set the element order to 2.',
        '좌굴은 2차 요소로만 풉니다. 1차 요소는 굽힘에서 크게 뻣뻣하므로 좌굴 하중이 높게 나오며, 가늘고 얇은 부품에서는 4 %에서 네 배 넘게까지 높습니다. 요소 차수를 2로 하세요.'];
    case 'buckling_displacement': {
      const ids = Array.isArray(p.conditions) && p.conditions.length ? p.conditions.join(', ') : null;
      return [`A buckling study multiplies every load by its factor, and a displacement held at a value other than 0 would be multiplied too${ids ? ` (${ids})` : ''}. Hold it at 0, or use a force or a pressure.`,
        `좌굴 스터디는 모든 하중에 배수를 곱하므로, 0이 아닌 값으로 붙잡은 변위도 함께 곱해집니다${ids ? `(${ids})` : ''}. 0으로 붙잡거나 힘이나 압력을 쓰세요.`];
    }
    case 'buckling_no_load':
      return ['Nothing loads the part in this buckling study: it has no load, or its loads cancel out, so nothing presses it and it cannot buckle. Buckling is found as a factor on the loads: add the load the part carries.',
        '이 좌굴 스터디에서는 부품에 하중이 걸리지 않습니다. 하중이 없거나 서로 상쇄되어 부품을 누르는 것이 없으므로 좌굴할 수 없습니다. 좌굴은 하중에 곱하는 배수로 찾습니다. 부품이 받는 하중을 더하세요.'];
    case 'buckling_none':
      // section 17.8: one wording for both causes (loads that pull, or a part too stocky)
      return ["The loads only pull the part, or press it too little to buckle it before its stress reaches Young's modulus: there is no buckling load. If the loads are meant to press the part, reverse them.",
        '하중이 부품을 당기기만 하거나, 응력이 영률에 이르기 전에 좌굴시킬 만큼 누르지 못합니다. 좌굴 하중이 없습니다. 하중이 부품을 누르도록 한 것이라면 하중을 뒤집으세요.'];
    case 'buckling_count': {
      const has = Number.isFinite(p.count) && Number.isFinite(p.found);
      return [has ? `Only ${p.found} of the ${p.count} load factors asked for were found. Ask for ${Math.max(1, p.found)} or fewer.` : 'Fewer load factors were found than the study asks for. Ask for fewer.',
        has ? `찾으려던 하중 배수 ${p.count}개 가운데 ${p.found}개만 찾았습니다. ${Math.max(1, p.found)}개 이하로 하세요.` : '스터디가 찾으려는 것보다 적은 하중 배수를 찾았습니다. 개수를 줄이세요.'];
    }
    case 'buckling':
      return ['The buckling solve failed its accuracy check, and nothing was saved. Try a different mesh size.',
        '좌굴 풀이가 정확도 검사를 통과하지 못해 아무것도 저장하지 않았습니다. 메시 크기를 바꿔 보세요.'];
    case 'buckling_memory': {
      const has = Number.isFinite(p.factor_mb) && Number.isFinite(p.limit_mb), u = Number.isFinite(p.unknowns);
      const en = has ? `The buckling solve${u ? ` of ${Number(p.unknowns).toLocaleString('en-US')} unknowns` : ''} would need about ${Math.round(p.factor_mb).toLocaleString('en-US')} MB, over the ${Math.round(p.limit_mb).toLocaleString('en-US')} MB limit.` : 'The buckling solve would need more memory than the limit.';
      const ko = has ? `좌굴 풀이${u ? `(미지수 ${Number(p.unknowns).toLocaleString('ko-KR')}개)` : ''}에 메모리가 약 ${Math.round(p.factor_mb).toLocaleString('ko-KR')} MB 들어 한도 ${Math.round(p.limit_mb).toLocaleString('ko-KR')} MB를 넘습니다.` : '좌굴 풀이에 한도보다 많은 메모리가 듭니다.';
      return [`${en} Use a larger mesh size, or leave bodies out under Bodies solved.`, `${ko} 메시 크기를 키우거나 푸는 바디에서 바디를 빼세요.`];
    }
    default:
      return null;
  }
}

function contactRefusal(p, doc, studyKind = null) {
  const who = andList(shownBodies(doc, p.bodies)), one = (p.bodies ?? []).length === 1;
  const pairs = (p.pairs ?? []).map(t => pairText(doc, t)).join(', ');
  const n = x => Number(x).toLocaleString('en-US'), nk = x => Number(x).toLocaleString('ko-KR');
  const [me, mk] = contactMotions(doc, p.free);
  switch (p.reason) {
    // the motion the load does work along (params.free, with its sense), named when it is plain
    case 'contact_lifts': {
      const [le, lk] = liftMotions(doc, p.free);
      return [`The load pulls ${who || 'the bodies'} off what ${one ? 'holds it' : 'holds them'}${le ? `: ${le}` : ''}. A contact can only push, so nothing balances this load. Change the load, or add a support that takes it.`,
        `하중이 ${who || '바디'}을(를) 받치는 곳에서 떼어 놓습니다${lk ? `(${lk})` : ''}. 접촉은 밀기만 하므로 이 하중을 받아 주는 것이 없습니다. 하중을 바꾸거나, 그것을 받는 지지 조건을 더하세요.`];
    }
    case 'contact_unfixed': {
      // one way, the motion keeps its sense (the other form, away from the contact) and is named when it is plain
      const [ue, uk] = p.one_way ? liftMotions(doc, p.free) : [me, mk];
      return [`The load is balanced, but ${who || 'the bodies'} can still move${p.one_way ? ' one way' : ''}${ue ? `: ${ue}` : ''}${p.one_way ? `, away from a contact that only holds ${one ? 'it' : 'them'} on one side` : ''}, so where ${one ? 'it ends' : 'they end'} up is not decided. Add a support along this motion.`,
        `하중은 평형이지만 ${who || '바디'}이(가) 아직 ${p.one_way ? '한쪽으로 ' : ''}움직일 수 있어${uk ? `(${uk})` : ''}${p.one_way ? ' 한쪽만 받치는 접촉에서 멀어질 수 있으므로' : ''} 어디에 자리 잡을지 정해지지 않습니다. 이 움직임을 막는 지지 조건을 더하세요.`];
    }
    case 'contact_settle':
      return [`The solve did not settle where the bodies press on each other${Number.isFinite(p.iterations) ? ` after ${n(p.iterations)} tries` : ''}. Hold each body with supports of its own where you can, or give the touching faces a smaller mesh size, and run again.`,
        `바디가 서로 누르는 곳을 ${Number.isFinite(p.iterations) ? `${nk(p.iterations)}번 시도해도 ` : ''}정하지 못했습니다. 가능하면 바디마다 자기 지지 조건으로 잡아 두거나, 맞닿은 면의 메시 크기를 줄여 다시 실행하세요.`];
    // section 11.9: a pair in contact whose two bodies bonded pairs also join (params.bonded, the tags of those pairs)
    case 'contact_same_group': {
      // the bonded pairs of the group (params.bonded) and, among them, those that alone part the two bodies
      const tags = (p.bonded ?? []).filter(t => typeof t === 'string'), split = t => t.replace(/^~/, '').split('|');
      const bodies = Array.isArray(p.bodies) && p.bodies.length === 2 ? p.bodies : typeof p.pair === 'string' ? split(p.pair) : null;
      const pair = pairText(doc, p.pair ?? p.bodies);
      if (!pair || !tags.length || !bodies) return null;
      const found = sameGroup(bodies, tags.map(split));
      const w = sameGroupWords(pair, tags.map(t => pairText(doc, t)), (found ? found.cuts : []).map(e => pairText(doc, e)));
      return [w.en, w.ko];
    }
    // a check of the program's own, not of the model, failed for a pair in contact (such as a worker face turned inward)
    case 'internal': {
      const pair = typeof p.pair === 'string' && /^~[^|]+\|[^|]+$/.test(p.pair) ? pairText(doc, p.pair) : null;
      if (!pair) return null;
      return [`An internal check of the contact solve failed for the pair in contact ${pair}: this is a fault in OpenPhysics, not in the model, and nothing was solved. Please report it with the model file.`,
        `접촉 쌍 ${pair}에서 접촉 풀이의 내부 검사가 실패했습니다. 모델이 아니라 OpenPhysics의 결함이며, 아무것도 풀지 않았습니다. 모델 파일과 함께 알려 주세요.`];
    }
    case 'contact_kind': {
      // the kind that refused: the study's when the caller names it, else the one kind of the document that refuses
      // contact (a thermo-structural or a buckling study, version 17 sections 11.4 and 17.5), neither named when it has both
      const refusing = [...new Set((doc?.studies ?? []).map(x => x?.kind).filter(k => k === 'thermo_structural' || k === 'buckling'))];
      // (with no document to go by, the thermo-structural study, the only kind that refused it before buckling)
      const kind = studyKind ?? (refusing.length === 1 ? refusing[0] : refusing.length ? null : 'thermo_structural');
      const them = pairs ? [` (${pairs})`, `(${pairs})`] : ['', ''];
      const todo = ['Set the pair to bonded or separated for this study, or leave one of its bodies out under Bodies solved.', '이 스터디에서는 그 쌍을 접합이나 분리로 두거나 푸는 바디에서 한 바디를 빼세요.'];
      if (kind === 'buckling')
        return [`A buckling study cannot solve a pair in contact${them[0]} in this version: buckling with contact is not built, and treating the pair as separated would let a part held only by pressing lose that hold. ${todo[0]}`,
          `이 버전에서 좌굴 스터디는 접촉 쌍${them[1]}을 풀 수 없습니다. 접촉이 있는 좌굴은 아직 없고, 그 쌍을 분리로 다루면 눌러서만 붙들린 부품이 그 붙듦을 잃기 때문입니다. ${todo[1]}`];
      if (kind === 'thermo_structural')
        return [`A thermo-structural study cannot solve a pair in contact${them[0]} in this version: contact is not solved together with heat and stress. ${todo[0]}`,
          `이 버전에서 열-구조 스터디는 접촉 쌍${them[1]}을 풀 수 없습니다. 접촉을 열, 응력과 함께 풀지 않기 때문입니다. ${todo[1]}`];
      return [`This study cannot solve a pair in contact${them[0]} in this version. ${todo[0]}`, `이 버전에서 이 스터디는 접촉 쌍${them[1]}을 풀 수 없습니다. ${todo[1]}`];
    }
    case 'contact_memory': {
      // version 17 section 11.10: at order 2 the count is the smaller of the factor's and the solve without a factor's,
      // so neither fits; without PyAMG on the server (params.iterative "unavailable", need_mb then the factor's) only the
      // factor was counted
      const has = Number.isFinite(p.need_mb) && Number.isFinite(p.limit_mb);
      const size = Number.isFinite(p.contact_vertices) ? [` (${n(p.contact_vertices)} vertices on the touching faces${Number.isFinite(p.unknowns) ? `, ${n(p.unknowns)} unknowns` : ''})`,
        `(맞닿은 면의 꼭짓점 ${nk(p.contact_vertices)}개${Number.isFinite(p.unknowns) ? `, 미지수 ${nk(p.unknowns)}개` : ''})`] : ['', ''];
      const two = p.element_order === 2, noAmg = two && p.iterative === 'unavailable';
      if (noAmg)
        return [`Factoring the contact solve would need ${has ? `about ${n(Math.round(p.need_mb))} MB, more than the limit of ${n(Math.round(p.limit_mb))} MB` : 'more memory than the limit'}${size[0]}, and solving it without a factor needs PyAMG, which is not installed on the server (pip install pyamg). Nothing was solved. Install PyAMG, or use a larger mesh size or first order.`,
          `접촉 풀이를 인수분해하려면 ${has ? `메모리가 약 ${nk(Math.round(p.need_mb))} MB 필요해 한도 ${nk(Math.round(p.limit_mb))} MB를 넘고` : '한도보다 많은 메모리가 필요하고'}${size[1]}, 인수분해 없이 풀려면 서버에 설치되지 않은 PyAMG가 필요합니다(pip install pyamg). 아무것도 풀지 않았습니다. PyAMG를 설치하거나, 메시 크기를 키우거나 1차로 푸세요.`];
      // at order 2 params.direct_mb is the factor's count (the server's, rounded up), beside the iteration's need_mb
      const factored = two && Number.isFinite(p.direct_mb) ? [` (about ${n(Math.round(p.direct_mb))} MB factored)`, `(인수분해하면 약 ${nk(Math.round(p.direct_mb))} MB)`] : ['', ''];
      return [`The contact solve would need ${has ? `about ${n(Math.round(p.need_mb))} MB${two ? ' even without a factor' : ''}${factored[0]}, more than the limit of ${n(Math.round(p.limit_mb))} MB` : 'more memory than the limit'}${size[0]}. Nothing was solved. Use a larger mesh size${two ? ' or first order' : ''}.`,
        `접촉 풀이에 ${has ? `${two ? '인수분해 없이도 ' : ''}메모리가 약 ${nk(Math.round(p.need_mb))} MB${factored[1]} 필요해 한도 ${nk(Math.round(p.limit_mb))} MB를 넘습니다` : '한도보다 많은 메모리가 필요합니다'}${size[1]}. 아무것도 풀지 않았습니다. 메시 크기를 키우${two ? '거나 1차로 푸' : ''}세요.`];
    }
    case 'contact_time': {
      // version 17 section 11.10: the contact solve stopped itself at the run's time left, between its solves
      const ran = Number.isFinite(p.duration_s) ? [` after ${n(Math.round(p.duration_s))} s`, `${nk(Math.round(p.duration_s))}초 뒤`] : ['', ''];
      const sets = Number.isSafeInteger(p.sets) && p.sets > 0 ? [`, in its ${ordinalEn(p.sets)} round of finding where the bodies press`, `바디가 누르는 곳을 찾는 ${nk(p.sets)}번째 차례에서`] : ['', ''];
      const of = Number.isFinite(p.unknowns) ? [` of ${n(p.unknowns)} unknowns`, `(미지수 ${nk(p.unknowns)}개)`] : ['', ''];
      const where = [ran[1], sets[1]].filter(Boolean).join(', ');
      return [`The contact solve${of[0]} did not finish within the study's time limit: it stopped itself${ran[0]}${sets[0]}. Nothing was saved. Use a larger mesh size, fewer bodies in contact, or first order.`,
        `접촉 풀이${of[1]}가 스터디의 시간 한도 안에 끝나지 않았습니다: ${where ? `${where} ` : ''}스스로 멈췄습니다. 아무것도 저장하지 않았습니다. 메시 크기를 키우거나, 접촉하는 바디를 줄이거나, 1차로 푸세요.`];
    }
    case 'contact':
      return [`The contact result failed a check before it was saved (no pressure below zero, equal and opposite forces on the two sides, each body balanced). Nothing was saved. ${RETRY[0]}`,
        `접촉 결과가 저장 전 검사(음수 압력 없음, 두 쪽의 힘이 같고 반대, 바디마다 평형)를 통과하지 못했습니다. 아무것도 저장하지 않았습니다. ${RETRY[1]}`];
    default: return null;
  }
}
const freeWords = free => {
  const words = (free ?? []).map(freeMotion);
  return [words.map(w => w[0]).join('; '), words.map(w => w[1]).join(', ')];
};
// version 13 (cad_document_v13.md section 5): the worker's face-table surface kinds
const SURFACE_WORDS = {plane: ['planar', '평면'], cylinder: ['a cylinder', '원기둥면'], cone: ['a cone', '원뿔면'], sphere: ['a sphere', '구면'], torus: ['a torus', '토러스면'], other: ['a free-form surface', '자유 곡면']};

/**
 * The words of an assembly's constraint diagnostics (cad_document_v13.md section 5), {en, ko}:
 * {degrees_of_freedom, free: [{instance, degrees_of_freedom, motions}], conflicting, redundant}, each
 * free instance with its free motions as version 11 words them.
 */
export function cadAssemblyDiagnostics(d = {}) {
  const dof = d.degrees_of_freedom ?? 0, free = d.free ?? [], conflicting = d.conflicting ?? [], redundant = d.redundant ?? [];
  if (!dof && !free.length && !conflicting.length && !redundant.length) return {en: 'The assembly is fully placed.', ko: '조립체가 완전히 배치되었습니다.'};
  const en = [], ko = [];
  if (dof || free.length) {
    const each = free.map(f => { const [me, mk] = freeWords(f.motions); return [`${f.instance} (${f.degrees_of_freedom} free${me ? `: ${me}` : ''})`, `${f.instance}(자유도 ${f.degrees_of_freedom}${mk ? `: ${mk}` : ''})`]; });
    en.push(`${dof} degree${dof === 1 ? '' : 's'} of freedom left${each.length ? ` in ${each.map(e => e[0]).join(', ')}` : ''}. Add a constraint, or fix the instance where it stands.`);
    ko.push(`자유도가 ${dof}개 남았습니다${each.length ? `: ${each.map(e => e[1]).join(', ')}` : ''}. 구속을 더하거나 인스턴스를 지금 자리에 고정하세요.`);
  }
  if (conflicting.length) {
    en.push(`Conflicting: ${list(conflicting)}; ${conflicting.length === 1 ? 'it cannot hold' : 'they cannot hold'} together with the constraints before ${conflicting.length === 1 ? 'it' : 'them'}. Remove or change ${conflicting.length === 1 ? 'it' : 'them'}.`);
    ko.push(`충돌하는 구속: ${list(conflicting)} · 앞선 구속과 함께 성립할 수 없습니다. 지우거나 바꾸세요.`);
  }
  if (redundant.length) {
    en.push(`Redundant: ${list(redundant)}; the constraints before ${redundant.length === 1 ? 'it already imply it' : 'them already imply them'}. Remove ${redundant.length === 1 ? 'it' : 'them'}.`);
    ko.push(`중복된 구속: ${list(redundant)} · 앞선 구속으로 이미 정해집니다. 지우세요.`);
  }
  return {en: en.join(' '), ko: ko.join(' ')};
}

/**
 * The notice of an assembly edit (cad_document_v13.md section 8, cadOperationNotice), {en, ko} or null:
 * {instances, bodies, interfaces, studies, unresolved, contacts: {appeared, lost}}, the keys that apply.
 */
export function cadAssemblyNotice(n) {
  if (!n) return null;
  const en = [], ko = [], pairs = ps => ps.map(x => Array.isArray(x) ? x.join(' · ') : String(x)).join(', ');
  if ((n.instances ?? []).length) { en.push(`The part edit changed instance ${list(n.instances)}.`); ko.push(`부품 편집이 인스턴스 ${list(n.instances)}을(를) 바꿨습니다.`); }
  if ((n.bodies ?? []).length) { en.push(`Body settings dropped: ${list(n.bodies)}.`); ko.push(`없어진 바디 설정: ${list(n.bodies)}.`); }
  if ((n.interfaces ?? []).length) { en.push(`Contact settings dropped: ${pairs(n.interfaces)}.`); ko.push(`없어진 접촉 설정: ${pairs(n.interfaces)}.`); }
  const studies = cadStudyBodiesNotice(n.studies);
  if (studies) { en.push(studies.en); ko.push(studies.ko); }
  if ((n.unresolved ?? []).length) { en.push(`Faces to confirm: ${list(n.unresolved)}; nothing meshes until each is resolved.`); ko.push(`확인할 면: ${list(n.unresolved)} · 모두 정할 때까지 메시를 만들지 않습니다.`); }
  const c = n.contacts ?? {};
  if ((c.appeared ?? []).length) { en.push(`New contacts (bonded): ${pairs(c.appeared)}.`); ko.push(`새 접촉(접합): ${pairs(c.appeared)}.`); }
  if ((c.lost ?? []).length) { en.push(`No longer touching: ${pairs(c.lost)}.`); ko.push(`더 이상 닿지 않음: ${pairs(c.lost)}.`); }
  return en.length ? {en: en.join(' '), ko: ko.join(' ')} : null;
}

// version 12 (cad_document_v12.md sections 9, 10)
const COMPARE_REASONS = {
  kind: ['they are not runs of the same kind of study', '같은 종류 스터디의 실행이 아닙니다'],
  mesh: ['their meshes differ, so only their summaries compare; the field maps need the same mesh', '메시가 달라 요약만 비교할 수 있습니다. 장 지도는 같은 메시가 필요합니다'],
  maps: ['one of them keeps no field maps, so only their summaries compare', '한쪽이 장 지도를 담지 않아 요약만 비교할 수 있습니다'],
};
const EXPORT_REASONS = {
  meshio: ['result files need the optional extra simcase[export] (meshio), which is not installed on the server', '결과 파일에는 선택 구성 simcase[export](meshio)가 필요한데 서버에 설치되어 있지 않습니다'],
  maps: ['the run keeps no field maps; run it again with its maps kept', '이 실행은 장 지도를 담지 않습니다. 지도를 담도록 다시 실행하세요'],
};
const SYMMETRY_REASONS = {
  not_planar: ['it is not flat; a symmetry plane must be a planar face', '평면이 아닙니다. 대칭면은 평평한 면이어야 합니다'],
  not_axis_aligned: ['it is not normal to the x, y or z axis; this version holds a symmetry face only on a plane normal to an axis. Use a fixed support or a prescribed displacement there, or turn the model so that the face is normal to an axis',
    'x, y, z축 중 하나에 수직이 아닙니다. 이 버전은 축에 수직인 평면의 대칭면만 지지합니다. 그 면에는 고정 지지나 변위 지정을 쓰거나 면이 축에 수직이 되도록 모델을 돌리세요'],
};
const ELECTRIC_REASONS = {
  no_conductor: () => ['no body conducts: give a material an electrical conductivity', '전기가 통하는 바디가 없습니다. 재료에 전기 전도율을 주세요'],
  insulator: p => [`face ${p.face ?? ''} has an electric condition but its body does not conduct; give its material an electrical conductivity, or remove the condition`.replace(/ {2,}/g, ' '),
    `면 ${p.face ?? ''}에 전기 조건이 있지만 그 바디에는 전기가 통하지 않습니다. 재료에 전기 전도율을 주거나 조건을 빼세요`.replace(/ {2,}/g, ' ')],
  anchor: p => [`${(p.bodies ?? []).length ? list(p.bodies) : 'a group of conducting bodies'} ${(p.bodies ?? []).length === 1 ? 'has' : 'have'} no face with a fixed potential, so the potential is not determined; add a potential (0 V for ground) to one of their faces`,
    `${(p.bodies ?? []).length ? list(p.bodies) : '전기가 통하는 바디 묶음'}에는 고정 전위가 있는 면이 없어 전위가 정해지지 않습니다. 면 하나에 전위(접지는 0 V)를 주세요`],
};
// cad_document_v16.md section 6.3: two bodies touch on free-form faces that are not the same surface. By how much says whether
// the difference is in the file; the usual cure is a hole cut with the part itself.
function unlikeFaces(p) {
  const bodies = (p.bodies ?? []).map(String), b = bodies.join(' and '), bk = bodies.join('와(과) ');
  const mm = x => String(Number(Number(x).toPrecision(2)));
  // a body made by Enclosure has its contacts from its construction: neither of these two causes arises there
  const around = [`If one of them was cut to fit round the other, make it with Enclosure around that body instead`, `한 바디를 다른 바디에 맞게 잘라 만들었다면, 자르는 대신 그 바디를 감싸는 외곽 영역으로 만드세요`];
  if (p.cause === 'kernel')
    return [`the contact area of ${b} cannot be computed: the geometry kernel failed to find where their faces meet. ${around[0]}; otherwise move or resize the cut a little`,
      `${bk}의 맞닿은 면적을 계산할 수 없습니다: 형상 커널이 두 바디의 면이 만나는 곳을 찾지 못했습니다. ${around[1]}. 그렇지 않으면 자르는 자리나 크기를 조금 바꾸세요`];
  if (p.cause === 'loose_torus')
    return [`${b} touch on face ${p.face ?? ''}, a free-form face close to a torus but up to ${mm(p.distance_mm)} mm off it, and such a contact is meshed only where that is within the curve tolerance (${mm(p.tolerance_mm)} mm). ${around[0]}. A curve tolerance a little above ${mm(p.distance_mm)} mm is worth a try too, but does not help every part`,
      `${bk}이(가) 면 ${p.face ?? ''}에서 닿습니다. 이 면은 원환면에 가까운 자유 곡면이지만 원환면에서 최대 ${mm(p.distance_mm)} mm 벗어나 있고, 이런 접촉은 그 차이가 곡선 허용 오차(${mm(p.tolerance_mm)} mm) 안일 때만 메시로 만듭니다. ${around[1]}. 곡선 허용 오차를 ${mm(p.distance_mm)} mm보다 조금 크게 주는 방법도 해 볼 수 있지만, 모든 부품에 통하지는 않습니다`];
  const cure = ['Cut one body with the other, or export both from the same model with all digits', '한 바디를 다른 바디로 잘라 내거나, 두 바디를 같은 모델에서 모든 자릿수로 내보내세요'];
  if (p.cause === 'area') {
    const [one, two] = (p.areas_mm2 ?? []).map(x => String(Number(Number(x).toPrecision(9))));
    return [`${b} touch on free-form faces that do not match: the contact measures ${one} mm² on one and ${two} mm² on the other. ${cure[0]}`,
      `${bk}이(가) 닿는 자유 곡면이 서로 맞지 않습니다: 접촉 넓이가 한쪽은 ${one} mm², 다른 쪽은 ${two} mm²입니다. ${cure[1]}`];
  }
  if (p.cause === 'rim')
    return [`${b} touch on a free-form face whose edge is not one line on both: the two run up to ${mm(p.distance_mm)} mm apart. It comes from the edges of the imported file or from the cut, and no mesh size changes it. Move the cut a little, or cut where no other face crosses the free-form one`,
      `${bk}이(가) 닿는 자유 곡면의 가장자리가 두 바디에서 한 선이 아닙니다: 두 선이 최대 ${mm(p.distance_mm)} mm 떨어져 있습니다. 가져온 파일의 모서리나 자른 자리에서 생기며, 메시 크기를 바꿔도 달라지지 않습니다. 자르는 자리를 조금 옮기거나, 다른 면이 자유 곡면을 가로지르지 않는 곳에서 자르세요`];
  return [`${b} touch on free-form faces that do not match: they lie up to ${mm(p.distance_mm)} mm apart, and only up to ${mm(p.limit_mm)} mm can be meshed. ${cure[0]}`,
    `${bk}이(가) 닿는 자유 곡면이 서로 맞지 않습니다: 최대 ${mm(p.distance_mm)} mm 떨어져 있는데, ${mm(p.limit_mm)} mm까지만 메시로 만들 수 있습니다. ${cure[1]}`];
}
const V6_MESH_REASONS = {
  // version 13: between instances, params.instances names them, and moving an instance clears it
  overlap: p => (p.instances ?? []).length
    ? [`the volumes of ${list(p.bodies ?? [])} overlap. Move instance ${list(p.instances)} apart, or change their constraints`, `${list(p.bodies ?? [])}의 부피가 겹칩니다. 인스턴스 ${list(p.instances)}을(를) 떼어 놓거나 구속을 바꾸세요`]
    : [`the volumes of ${list(p.bodies ?? [])} overlap. Join, cut or move them`, `${list(p.bodies ?? [])}의 부피가 겹칩니다. 합치거나 빼거나 옮기세요`],
  // version 13 (section 7): a thin penetration between placed bodies is also refused as contact
  contact: p => ['distance', 'area', 'rim', 'kernel', 'loose_torus'].includes(p.cause) ? unlikeFaces(p)
    : (p.bodies ?? []).some(b => String(b).includes(':'))
    ? [`${list(p.bodies ?? [])} press into each other by a hair (more than 1e-8 mm, less than 1e-4 mm), which the kernel cannot mesh as a contact. Let their faces touch exactly (a mate with offset 0) or move them apart`, `${list(p.bodies ?? [])}이(가) 아주 조금(1e-8 mm 초과, 1e-4 mm 미만) 파고들어 커널이 접촉으로 메시를 만들 수 없습니다. 면이 정확히 닿게 하거나(offset 0인 맞댐) 떼어 놓으세요`]
    : [`the contact area of ${list(p.bodies ?? [])} cannot be computed`, `${list(p.bodies ?? [])}의 맞닿은 면적을 계산할 수 없습니다`],
  surface: p => {
    const f = String(p.face ?? ''), unnamed = f.startsWith('?');
    const en = unnamed ? `a face without a name on ${f.slice(1).split('/')[0]}` : `face ${f}`;
    const ko = unnamed ? `${f.slice(1).split('/')[0]}의 이름 없는 면을` : `면 ${f}을(를)`;
    // cause display (cad_document_v6.md section 8): the kernel's display mesh gives the face no triangle (a horn
    // torus), so no size or tolerance helps; without a cause, a face too fine for the element limit
    if (p.cause === 'display')
      return [`${en} cannot be sampled: the CAD kernel draws no part of it. This surface shape is not supported; a surface that meets its own axis, such as a torus whose tube touches the axis, does this. Change the shape, for example move the profile off the axis`,
        `${ko} 나눌 수 없습니다: CAD 커널이 그 면을 전혀 그리지 못합니다. 이 곡면 모양은 지원하지 않습니다. 자기 축에 닿는 곡면(관이 축에 닿는 토러스 등)이 이렇습니다. 모양을 바꾸세요. 예를 들어 프로파일을 축에서 떼어 놓으세요`];
    // cause off_surface (cad_document_v16.md section 10): an edge sample lies farther from the face's surface than the
    // curve tolerance, so no split brings it within; the mesh size does not change that
    if (p.cause === 'off_surface') {
      const d = Number.isFinite(p.distance_mm) ? String(Number(Number(p.distance_mm).toPrecision(3))) : null;
      const edge = Array.isArray(p.edge_faces) && p.edge_faces.length ? p.edge_faces.map(x => String(x)) : null;
      const name = x => x.startsWith('?') ? [`a face without a name on ${x.slice(1).split('/')[0]}`, `${x.slice(1).split('/')[0]}의 이름 없는 면`] : [x, x];
      const enEdge = edge ? `the edge between ${edge.map(x => name(x)[0]).join(' and ')}` : 'one of its edges';
      const koEdge = edge ? `${edge.map(x => name(x)[1]).join('과(와) ')} 사이의 모서리` : '모서리 하나';
      return [`${en} cannot be meshed: ${enEdge} lies ${d ? `up to ${d} mm ` : ''}off the face's surface, farther than the curve tolerance, so no split of the face reaches it. A smaller or larger mesh size does not change this; a curve tolerance above ${d ? `${d} mm` : 'that distance'}, or a repair of the body (Clean-up and regions › Repair), may`,
        `${ko} 메시로 나눌 수 없습니다: ${koEdge}이(가) 면의 곡면에서 ${d ? `최대 ${d} mm ` : ''}떨어져 있어 곡선 허용오차보다 멀고, 면을 어떻게 나눠도 닿지 않습니다. 메시 크기를 줄이거나 키워도 달라지지 않습니다. 곡선 허용오차를 ${d ? `${d} mm` : '그 거리'}보다 크게 하거나 바디를 수리하면(정리와 영역 › 수리) 될 수 있습니다`];
    }
    return [`${en} cannot be sampled within the element limit. Try a larger size or curve tolerance`, `${ko} 요소 한도 안에서 나눌 수 없습니다. 크기나 곡선 허용오차를 키워 보세요`];
  },
  // stage 8 (the server's prototype, cad_mesh.near_contact_gap): two bodies whose outer faces face each other
  // closer than a fraction of the smaller body size without touching. The limit scales with the mesh size
  // used for the pair (the target size, or a body's smaller mesh_size), so a target size below that size
  // times gap_mm / limit_mm resolves the gap; without the size the run used, no number is given.
  gap: (p, {doc = null, h_mm = null} = {}) => {
    const bodies = (p.bodies ?? []).map(String), b = bodies.length === 2 ? `${bodies[0]} and ${bodies[1]}` : list(bodies);
    const bk = bodies.length === 2 ? `${bodies[0]}와(과) ${bodies[1]}` : list(bodies);
    const g = Number.isFinite(p.gap_mm) ? sig3(p.gap_mm) : null, lim = Number.isFinite(p.limit_mm) ? sig3(p.limit_mm) : null;
    const faces = (p.faces ?? []).map(String), area = Number.isFinite(p.area_mm2) && p.area_mm2 > 0 ? String(Number(p.area_mm2.toPrecision(2))) : null;
    // a face without a fixed reference comes as "?<body>/<n>" from the server: named by its body, not by the tag
    const faceEn = f => f.startsWith('?') ? `a face without a name on ${f.slice(1).split('/')[0]}` : f;
    const faceKo = f => f.startsWith('?') ? `${f.slice(1).split('/')[0]}의 이름 없는 면` : f;
    const where = faces.length ? [` (${faces.every(f => f.startsWith('?')) ? '' : 'faces '}${faces.map(faceEn).join(', ')}${area ? `, about ${area} mm²` : ''})`,
      `(${faces.every(f => f.startsWith('?')) ? '' : '면 '}${faces.map(faceKo).join(', ')}${area ? `, 약 ${area} mm²` : ''})`] : ['', ''];
    const below = lim ? [`, closer than the ${lim} mm this mesh size can resolve`, ` 이 메시 크기가 나눌 수 있는 ${lim} mm보다 가깝습니다.`] : ['', ''];
    const used = gapSizeUsed(doc, h_mm, bodies);
    const size = used && Number.isFinite(p.gap_mm) && p.limit_mm > 0 ? sig3(used * p.gap_mm / p.limit_mm) : null;
    const fix = size ? [`a target size below ${size} mm`, `목표 요소 크기를 ${size} mm보다 작게`] : ['a smaller target size', '목표 요소 크기를 더 작게'];
    return [`bodies ${b} face each other ${g ?? 'closely'}${g ? ' mm apart' : ''} without touching${where[0]}${below[0]}. Close the gap so that the faces touch, or use ${fix[0]} so that the mesh resolves it`,
      `바디 ${bk}이(가) 닿지 않은 채 ${g ? g + ' mm 떨어져 ' : '가깝게 '}마주 봅니다${where[1]}.${below[1]} 면이 닿도록 틈을 없애거나, 메시가 틈을 나눌 수 있게 ${fix[1]} 하세요`];
  },
};
// the mesh size used for a pair of bodies, in mm, as the server's SizeField.body_size: the smaller of the
// target size and each body's mesh_size (in the document unit); null without a target size
const UNIT_MM = {mm: 1, cm: 10, m: 1000, in: 25.4};
function gapSizeUsed(doc, h_mm, bodies) {
  if (!(Number(h_mm) > 0)) return null;
  const scale = UNIT_MM[doc?.unit ?? 'mm'] ?? 1;
  const caps = (doc?.bodies ?? []).filter(e => bodies.includes(String(e.body)) && Number(e.mesh_size) > 0).map(e => Number(e.mesh_size) * scale);
  return Math.min(Number(h_mm), ...caps);
}
const sig3 = x => String(Number(Number(x).toPrecision(3)));
const QUALITY_REASONS = {
  orientation: ['a tetrahedron has no positive volume', '부피가 양수가 아닌 사면체가 있습니다'],
  missing: ['a body or a face is missing from the mesh', '메시에 빠진 바디나 면이 있습니다'],
  volume: ['the mesh volume of the body differs from the model', '바디의 메시 부피가 모델과 다릅니다'],
  area: ['the mesh area of the face differs from the model', '면의 메시 넓이가 모델과 다릅니다'],
};
// CAD_MESH_QUALITY reason mesher: the mesher failed on a valid model, at this stage (the server's list,
// by meshloom's error kind). The first three depend on the size and the tolerance; plc, regions and
// internal are defects of Studio's own, which the user reports rather than works around.
const MESHER_STAGES = {
  recovery: ['boundary recovery', '경계 복원'],
  insertion: ['point insertion', '점 삽입'],
  rounding: ['rounding', '반올림'],
};
const MESHER_DEFECTS = new Set(['plc', 'regions', 'internal']);
// the advice of a mesh that can be helped by another size or tolerance
/** Version 16 section 31: by default the memory limit of one solve follows the computer's memory (three quarters of it, or
 * of its container's limit), unless the server's setting names one; said after a memory refusal's own advice, which it
 * does not replace (a larger limit is not promised to help). */
const SOLVE_LIMIT = [' By default the limit follows this computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_MEMORY_LIMIT_MB changes it.',
  ' 한도는 기본으로 이 컴퓨터의 메모리를 따르며, Studio 서버의 설정 OPENPHYSICS_CAD_MEMORY_LIMIT_MB로 바꿀 수 있습니다.'];
const RETRY = ['Try a different curve tolerance or mesh size; the model is unchanged.', '곡선 허용오차나 메시 크기를 바꿔 보세요. 모델은 바뀌지 않았습니다.'];
/**
 * Version 16 section 21.5: where the mesher's refusal (CAD_MESH_QUALITY `sliver`, CAD_MESH_TIMEOUT) carries
 * `smaller_size: true` with the refused target size `h_mm`, a smaller size is worth trying too. Neither a size nor that
 * the mesh will succeed is said: the params cannot set one. [en, ko] with a leading space, or null without the keys.
 */
export function smallerSizeText(p = {}) {
  if (p?.smaller_size !== true || !(Number.isFinite(p.h_mm) && p.h_mm > 0)) return null;
  const mm = String(Number(Number(p.h_mm).toPrecision(6)));
  return [` A mesh size smaller than ${mm} mm may also be worth trying.`, ` ${mm} mm보다 작은 메시 크기도 해 볼 만합니다.`];
}
const MESH_REASONS = {
  bodies: ['it has more than one body', '바디가 둘 이상입니다'],
  curved: ['it has a face that is not planar', '평면이 아닌 면이 있습니다'],
  inner_loop: ['it has a face with a hole in it', '구멍이 있는 면이 있습니다'],
};
// CAD_REVOLVE and CAD_HOLE reasons as the server gives them (params.reason)
const REVOLVE_REASONS = {
  axis: ['the axis must be a construction line of the sketch, or its x or y axis', '축은 스케치의 보조선이거나 스케치 x·y축이어야 합니다'],
  crosses: ['the profile crosses the axis; it must lie on one side of it and may touch it', '윤곽이 축을 가로지릅니다. 윤곽은 축의 한쪽에 있어야 하며 축에 닿는 것은 됩니다'],
  kernel: REASONS.kernel,
  any: ['the profile must lie on one side of the axis, and the axis must be a construction line of the sketch or its x or y axis', '윤곽은 축의 한쪽에 있어야 하고, 축은 스케치의 보조선이거나 스케치 x·y축이어야 합니다'],
};
const HOLE_REASONS = {
  sketch: ['a hole sketch holds points only, with no curves', '구멍 스케치에는 곡선 없이 점만 있어야 합니다'],
  apart: ['a hole does not meet the body', '구멍이 바디와 만나지 않습니다'],
  kernel: REASONS.kernel,
  any: ['the hole sketch must hold points only and every hole must meet the body', '구멍 스케치는 점만 담아야 하고 모든 구멍이 바디와 만나야 합니다'],
};
const KEPT = ['The last valid model is kept.', '마지막으로 유효한 모델을 유지합니다.'];
const mib = b => `${Number((b / 1048576).toPrecision(3))} MiB`;
// stage 7c section 1.4: the new file's solids of the same product names, for the user to choose from
const replaceCandidates = p => {
  const list = (p.candidates ?? []).map(c => `#${c.item}${c.occurrence?.length ? ' [' + c.occurrence.join('.') + ']' : ''}`).join(', ');
  return list ? [`The file was not replaced; solids of the same name in the new file: ${list}. Choose the import's solid again to use it`,
    `파일을 바꾸지 않았습니다. 새 파일에서 이름이 같은 솔리드: ${list}. 쓰려면 가져오기의 솔리드를 다시 고르세요`]
    : ['The file was not replaced; the new file has no solid of the same name', '파일을 바꾸지 않았습니다. 새 파일에는 이름이 같은 솔리드가 없습니다'];
};
// CAD_IMPORT reasons (cad_document_v7.md sections 3 and 4); params.message stays in the details view
// cad_document_v16.md sections 3, 4.2 and 4.6: a file that is neither STEP nor Fixed ASCII IGES, an IGES
// model space scale, and a placement that is not a rigid motion
const IGES_FORMS = {compressed: ['Compressed ASCII', '압축 ASCII'], binary: ['Binary', '바이너리']};
const placementWords = p => {
  const scale = Array.isArray(p.scale) ? p.scale : [], mirrors = Number(p.determinant) < 0;
  const scales = scale.some(x => Math.abs(Number(x) - 1) > 1e-9);
  const what = mirrors && scales ? ['mirrors and scales', '대칭하고 축척합니다'] : mirrors ? ['mirrors', '대칭합니다'] : ['scales', '축척합니다'];
  const at = Array.isArray(p.occurrence) && p.occurrence.length ? [`the placement [${p.occurrence.join('.')}]`, `배치 [${p.occurrence.join('.')}]이(가)`]
    : ['the transformation of the solid', '솔리드의 변환이'];
  const detail = [Number.isFinite(Number(p.determinant)) ? `determinant ${fmt(p.determinant)}` : null, scale.length ? `column lengths ${scale.map(fmt).join(', ')}` : null].filter(Boolean).join('; ');
  const detailKo = [Number.isFinite(Number(p.determinant)) ? `행렬식 ${fmt(p.determinant)}` : null, scale.length ? `열 길이 ${scale.map(fmt).join(', ')}` : null].filter(Boolean).join('; ');
  return [`${at[0]} ${what[0]} it${detail ? ` (${detail})` : ''}, and a body is placed by rotations and translations only. Remove the mirror or the scale in its CAD program and export it again`,
    `${at[1]} 솔리드를 ${what[1]}${detailKo ? `(${detailKo})` : ''}. 바디는 회전과 이동으로만 배치합니다. 원래 CAD 프로그램에서 대칭이나 축척을 없애고 다시 내보내세요`];
};
const IMPORT_REASONS = {
  format: p => p.format === 'iges'
    ? [`the file is IGES in the ${IGES_FORMS[p.form]?.[0] ?? String(p.form ?? 'unknown')} form, which this version does not read. Save it from its CAD program as IGES in the Fixed ASCII form (the usual one), or as STEP`,
      `이 파일은 ${IGES_FORMS[p.form]?.[1] ?? String(p.form ?? '알 수 없는')} 형식의 IGES로, 이 버전은 읽지 못합니다. 원래 CAD 프로그램에서 고정 ASCII 형식(보통 형식)의 IGES나 STEP으로 저장하세요`]
    : [`the file is neither STEP (its first line is not ISO-10303-21;) nor IGES (its first line has no S in column 73 and 1 in column 80)${p.found ? `; its first line begins "${String(p.found)}"` : ''}`,
      `이 파일은 STEP(첫 줄이 ISO-10303-21;)도 IGES(첫 줄 73열에 S, 80열에 1)도 아닙니다${p.found ? `. 첫 줄의 시작: "${String(p.found)}"` : ''}`],
  // cad_document_v16.md section 4.6: a STEP file's length unit that is stated and cannot be read (params.message
  // names the entity, for the details view), or an IGES file's model space scale
  units: p => p.format === 'step' ? ['the file states a length unit that cannot be read, so the size of the part is not known. Export it again from its CAD program with its unit set, for example millimetres',
    '파일에 적힌 길이 단위를 읽을 수 없어 부품의 크기를 알 수 없습니다. 원래 CAD 프로그램에서 단위(예: 밀리미터)를 정해 다시 내보내세요'] : [`the IGES file's model space scale is ${Number.isFinite(Number(p.scale)) ? fmt(p.scale) : 'not 1'}, so its lengths are not in the unit it states. Export it again with a model space scale of 1`,
    `IGES 파일의 모델 공간 축척${Number.isFinite(Number(p.scale)) ? `(${fmt(p.scale)})` : ''}이 1이 아니어서, 길이가 파일이 밝힌 단위로 되어 있지 않습니다. 모델 공간 축척 1로 다시 내보내세요`],
  placement: p => placementWords(p),
  // cad_document_v16.md sections 4.2 and 9: version 13's limits on an assembly made from a file
  assembly_size: p => [`the file places ${p.instances ?? '?'} instances of ${p.part_definitions ?? '?'} parts, and an assembly holds at most ${p.instance_limit ?? 64} instances and ${p.part_definition_limit ?? 32} part definitions. Import the solids you need into one part instead`,
    `파일이 부품 ${p.part_definitions ?? '?'}개의 인스턴스 ${p.instances ?? '?'}개를 배치하는데, 조립체는 인스턴스 ${p.instance_limit ?? 64}개, 부품 정의 ${p.part_definition_limit ?? 32}개까지입니다. 필요한 솔리드만 골라 한 부품으로 가져오세요`],
  // the text rules of cad_document_v16.md section 3 hold for STEP and IGES alike
  encoding: () => ['it is not a text file in UTF-8 with only CR, LF and TAB as control characters, as STEP and IGES files are. Studio does not convert files',
    'STEP·IGES 파일처럼 제어 문자가 CR, LF, TAB뿐인 UTF-8 텍스트가 아닙니다. Studio는 파일을 변환하지 않습니다'],
  size: p => [`the files of a model hold at most ${mib(p.limit ?? 10485760)} together, and this one would make ${mib(p.bytes ?? 0)}`,
    `모델의 파일은 모두 합쳐 ${mib(p.limit ?? 10485760)}까지인데, 이 파일을 더하면 ${mib(p.bytes ?? 0)}가 됩니다`],
  hash: p => [`the text of ${p.field === 'bytes' ? 'a file does not have its recorded length' : 'a file does not match its recorded SHA-256'}, so it was edited outside Studio. Open the original file again`,
    `${p.field === 'bytes' ? '파일 텍스트의 길이가 기록과 다릅니다' : '파일 텍스트가 기록된 SHA-256과 맞지 않습니다'}. Studio 밖에서 고쳐진 것이므로 원래 파일을 다시 여세요`],
  // an IGES file whose Global section, which states its unit, has a card missing, doubled or out of place
  read: p => p.section === 'G' ? ['the IGES file is damaged: a line of its Global section, which states its unit, is missing, doubled or out of place. Get the file again, or export it again from its CAD program',
    'IGES 파일이 손상되었습니다. 단위를 밝히는 Global 구역의 줄이 빠졌거나 겹쳤거나 자리를 벗어났습니다. 파일을 다시 받거나 원래 CAD 프로그램에서 다시 내보내세요']
    // its Directory section, whose places every pointer in the file names
    : p.section === 'D' ? ['the IGES file is damaged: a line of its Directory section, which lists everything in the file, is missing, doubled or out of place. Get the file again, or export it again from its CAD program',
      'IGES 파일이 손상되었습니다. 파일의 모든 내용을 나열하는 디렉터리 구역의 줄이 빠졌거나 겹쳤거나 자리를 벗어났습니다. 파일을 다시 받거나 원래 CAD 프로그램에서 다시 내보내세요']
    : ['the STEP reader cannot read the file (its syntax, a construct this version does not support, or a limit of the reader)',
    'STEP 읽기가 이 파일을 읽지 못합니다(문법, 이 버전이 지원하지 않는 구성, 읽기 한도)'],
  // the reader found no B-rep solid; a file of surfaces, wires, triangles (tessellated AP242) or annotations only
  empty: () => ['the file holds no solid. It may hold only surfaces, wires, triangle meshes or annotations; export the part from its CAD program as a solid (a B-rep solid model)',
    '파일에 솔리드가 없습니다. 곡면, 선, 삼각형 메시나 주석만 담고 있을 수 있습니다. 원래 CAD 프로그램에서 부품을 솔리드(B-rep 솔리드 모델)로 내보내세요'],
  // version 16 sections 4.4 and 9: faces of the file share edges three or more times (a fill or construction face
  // on a solid's edges), so no solid could be made; params {edges_over_two, faces (the format's face numbers, at most 20)}
  nonmanifold: p => {
    const n = Number.isInteger(p.edges_over_two) && p.edges_over_two > 0 ? p.edges_over_two : null;
    const faces = Array.isArray(p.faces) ? p.faces.filter(f => Number.isInteger(f) || typeof f === 'string') : [];
    const shown = faces.slice(0, 5).map(f => '#' + f).join(', '), more = faces.length > 5 ? faces.length - 5 : 0;
    const fe = faces.length ? `; faces ${shown}${more ? ` and ${more} more` : ''}` : '', fk = faces.length ? `, 면 ${shown}${more ? ` 외 ${more}개` : ''}` : '';
    const ee = n ? ` (${n} edge${n === 1 ? '' : 's'} used by three or more faces${fe})` : faces.length ? ` (${fe.slice(2)})` : '';
    const ek = n ? `(세 면 이상이 쓰는 모서리 ${n}개${fk})` : faces.length ? `(${fk.slice(2)})` : '';
    return [`the file has a face that shares edges with the solid${ee}, so no solid could be made. Remove the extra face, often a fill or construction face, in the CAD program that wrote the file`,
      `파일에 솔리드와 모서리를 나눠 쓰는 면이 있어${ek} 솔리드를 만들 수 없습니다. 파일을 쓴 CAD 프로그램에서 덧붙은 면(흔히 채움면이나 작도면)을 지우세요`];
  },
  item: p => p.import
    // stage 7c section 1.4: a replaced file that numbers its solids differently
    ? [`the new file has no solid ${p.item} at the placement ${p.import} reads: it numbers its solids differently. ${replaceCandidates(p)[0]}`,
      `새 파일에는 ${p.import}이(가) 읽는 배치에 솔리드 ${p.item}이(가) 없습니다. 파일이 솔리드 번호를 다르게 매깁니다. ${replaceCandidates(p)[1]}`]
    : [`the file has no solid ${p.item ?? ''} at that placement`.replace(/ {2,}/g, ' '), `파일의 그 배치에 솔리드 ${p.item ?? ''}이(가) 없습니다`.replace(/ {2,}/g, ' ')],
  renumbered: p => [`another solid is at number ${p.item} in the new file, not the one ${p.import} reads: it numbers its solids differently. ${replaceCandidates(p)[0]}`,
    `새 파일의 ${p.item}번은 ${p.import}이(가) 읽는 솔리드가 아닌 다른 솔리드입니다. 파일이 솔리드 번호를 다르게 매깁니다. ${replaceCandidates(p)[1]}`],
  open: p => {
    // version 16 section 4.4: the refusal's params carry the listing's open_kind and measures
    if (p.open_kind === 'surface_model' || p.open_kind === 'open_solid') {
      const [en, ko] = openShellWords(p);
      return [`the solid is not closed. ${en}`.replace(/\.$/, ''), `솔리드가 닫혀 있지 않습니다. ${ko}`.replace(/\.$/, '')];
    }
    return [`the solid is not closed${Number.isInteger(p.faces) && Number.isInteger(p.file_faces) ? ` (${p.faces} of its ${p.file_faces} faces were read)` : ''}. A surface model or a shell with gaps cannot become a body`,
      `솔리드가 닫혀 있지 않습니다${Number.isInteger(p.faces) && Number.isInteger(p.file_faces) ? `(면 ${p.file_faces}개 중 ${p.faces}개를 읽음)` : ''}. 곡면 모델이나 틈이 있는 셸은 바디가 될 수 없습니다`];
  },
  // boxes from 0.0001 mm to 1 km are measured; one of 0.00001 mm and one of 2 km are not: nearly always a wrong unit
  unmeasured: () => ['the solid cannot be measured: it is far larger or smaller than the CAD kernel handles (about 0.0001 mm to 1 km). Its unit is probably wrong; check the unit in its CAD program and export it again',
    '솔리드를 잴 수 없습니다. CAD 커널이 다루는 크기(약 0.0001 mm에서 1 km)보다 훨씬 크거나 작습니다. 단위가 잘못되었을 가능성이 큽니다. 원래 CAD 프로그램에서 단위를 확인하고 다시 내보내세요'],
  // the import's repair closes gaps up to 0.001 mm (version 7 section 4); the user's way out is the source file
  invalid: p => [`the solid fails the validity check${p.checks?.length ? ' (' + list(p.checks) + ')' : ''}, and the import's repair (gaps up to 0.001 mm) does not make it valid. Export it again from its CAD program, for example with a tighter tolerance or as a single solid`,
    `솔리드가 유효성 검사${p.checks?.length ? '(' + list(p.checks) + ')' : ''}를 통과하지 못하고, 가져오기 복구(0.001 mm까지의 틈)로도 유효해지지 않습니다. 원래 CAD 프로그램에서 더 엄격한 허용오차나 솔리드 하나로 다시 내보내 보세요`],
};
// CAD_EDGE reasons (section 6)
const EDGE_REASONS = {
  none: () => ['its two faces share no edge. Pick an edge in the view', '두 면이 모서리를 공유하지 않습니다. 보기에서 모서리를 고르세요'],
  several: p => [`its two faces meet along ${p.count ?? 'several'} separate chains of edges, which this version cannot name`,
    `두 면이 서로 떨어진 모서리 사슬 ${p.count ?? '여러'}개에서 만나며, 이 버전은 이런 모서리를 이름할 수 없습니다`],
  body: () => ['it is not on the body of the feature', '형상의 바디 위에 있지 않습니다'],
};

// version 8 (cad_document_v8.md sections 3 and 6): faces that cannot name a direction or a workplane
const ROLE_WORDS = {
  copy: ['it is a face of a pattern copy, which this version does not use for directions and planes', '패턴 복사본의 면이며, 이 버전은 이런 면을 방향이나 평면에 쓰지 않습니다'],
  inner: ["it is a shell's inner wall, which this version does not use for directions and planes", '셸의 안쪽 벽이며, 이 버전은 이런 면을 방향이나 평면에 쓰지 않습니다'],
  drafted: ['it is a drafted face, which this version does not use for directions and planes', '구배를 준 면이며, 이 버전은 이런 면을 방향이나 평면에 쓰지 않습니다'],
  // version 9 (cad_document_v9.md section 5): only a sweep's start cap and a loft's caps may
  wall: ['it is a wall of a sweep or a loft, which does not hold a plane or a direction', '스윕이나 로프트의 벽이며, 평면이나 방향이 될 수 없습니다'],
  swept_end: ["it is a sweep's end cap, which the path has moved; use its start cap or the profile's plane", '경로를 따라 옮겨진 스윕의 끝면입니다. 시작면이나 단면 평면을 쓰세요'],
};
// the words of a pattern's copy k of a feature (params {copy, feature})
const copyWords = p => Number.isInteger(p.copy) && p.feature ? [`copy ${p.copy} of ${p.feature}`, `${p.feature}의 복사본 ${p.copy}`]
  : p.feature ? [`a copy of ${p.feature}`, `${p.feature}의 복사본`] : ['a copy', '복사본'];
const PATTERN_CAUSES = {
  kind: f => [`${f} cannot be repeated: a pattern repeats extrusions and revolves that join, cut or intersect, and holes`,
    `${f}은(는) 반복할 수 없습니다. 패턴은 합치기·빼기·교차 돌출과 회전, 구멍만 반복합니다`],
  new: f => [`${f} would make a new body, and a pattern repeats only features that join, cut or intersect. Keep its operation, or remove it from the pattern first`,
    `${f}이(가) 새 바디를 만들게 되는데, 패턴은 합치기·빼기·교차 형상만 반복합니다. 연산을 그대로 두거나 먼저 패턴에서 빼세요`],
  body: f => [`${f} is on another body than the pattern. A pattern repeats features of its own body; remove ${f} from the pattern first, or keep its body`,
    `${f}이(가) 패턴과 다른 바디에 있습니다. 패턴은 자기 바디의 형상만 반복하므로 먼저 패턴에서 빼거나 바디를 그대로 두세요`],
};
// CAD_RANGE of the version 8 fields, by the command's op and the last key of the path
const V8_RANGES = {
  'shell/thickness': ['wall thickness', '벽 두께', '0.001–1,000 mm', '0.001~1,000 mm'],
  'pattern/spacing': ['spacing', '간격', '0.001–1,000 mm', '0.001~1,000 mm'],
  'pattern/count': ['count', '개수', 'a whole number from 2 to 64, the original included', '원본을 포함해 2~64의 정수'],
  'pattern/angle': ['angle', '각도', '1–360 degrees', '1~360도'],
  'draft/angle': ['draft angle', '구배 각도', '0.1–45 degrees', '0.1~45도'],
  // version 9: a helix's pitch and turns (path/pitch, path/turns)
  'sweep/pitch': ['helix pitch', '나선 피치', '0.001–1,000 mm', '0.001~1,000 mm'],
  'sweep/turns': ['number of helix turns', '나선 회전 수', '0.1–20', '0.1~20'],
};

// version 9 (cad_document_v9.md sections 3, 4 and 6)
const SWEEP_PATH = {
  empty: () => ['it has no line or arc', '선이나 원호가 없습니다'],
  circle: p => [`it holds a circle${p.curve ? ' (' + p.curve + ')' : ''}; a path is lines and arcs only`, `원${p.curve ? '(' + p.curve + ')' : ''}이 있습니다. 경로는 선과 원호로만 이룹니다`],
  branch: p => [`three or more curves meet at ${p.point ? 'point ' + p.point : 'one point'}; a path is one chain`, `${p.point ? '점 ' + p.point + '에서' : '한 점에서'} 곡선 셋 이상이 만납니다. 경로는 한 줄로 이어져야 합니다`],
  closed: () => ['it is closed; a path in this version has two ends', '닫혀 있습니다. 이 버전의 경로는 끝이 둘이어야 합니다'],
  several: () => ['its curves form more than one chain', '곡선이 둘 이상의 줄로 나뉩니다'],
};
const SWEEP_START = {
  off_plane: () => ["neither end of the path lies in the profile's plane. Draw the profile on a plane through one end", '경로의 어느 끝도 단면 평면 위에 없습니다. 경로 한 끝을 지나는 평면에 단면을 그리세요'],
  // cad_document_v9.md section 3: both ends lie in the plane and the plane is perpendicular to the path at both
  both_ends: () => ["both ends of the path lie in the profile's plane, and the plane is perpendicular to the path at both, so its start is not known. Move the profile to one end, or tilt the path at the other",
    '경로의 두 끝이 모두 단면 평면 위에 있고 두 끝 모두에서 경로에 수직이어서 시작점을 정할 수 없습니다. 단면을 한쪽 끝으로 옮기거나 다른 쪽 끝에서 경로 방향을 바꾸세요'],
  not_perpendicular: p => [`the profile's plane is not perpendicular to the path where it starts${Number.isFinite(p.angle) ? ` (off by ${fmt(p.angle)} degrees)` : ''}; Studio does not move it`,
    `단면 평면이 경로 시작점에서 경로에 수직이 아닙니다${Number.isFinite(p.angle) ? `(${fmt(p.angle)}도 어긋남)` : ''}. Studio는 단면을 옮기지 않습니다`],
};
const SWEEP_HELIX = {
  plane: () => ["the profile's plane does not contain the helix axis", '단면 평면이 나선 축을 품지 않습니다'],
  axis: () => ['a region of the profile crosses the helix axis', '단면의 영역이 나선 축을 가로지릅니다'],
  hole: () => ['a region of the profile has a hole, and a helix sweeps outer outlines only', '단면 영역에 구멍이 있는데, 나선 스윕은 바깥 윤곽만 씁니다'],
  overlap: (p, u) => [`the turns overlap: the pitch${Number.isFinite(p.pitch) ? ' ' + fmt(p.pitch) + ' ' + u : ''} is below the profile's extent along the axis${Number.isFinite(p.extent) ? ' (' + fmt(p.extent) + ' ' + u + ')' : ''}. Use a larger pitch`,
    `회전이 겹칩니다: 피치${Number.isFinite(p.pitch) ? ' ' + fmt(p.pitch) + ' ' + u : ''}가 축 방향 단면 크기${Number.isFinite(p.extent) ? '(' + fmt(p.extent) + ' ' + u + ')' : ''}보다 작습니다. 피치를 키우세요`],
};
const LOFT_SECTION = {
  none: () => ['it has no closed outline', '닫힌 윤곽이 없습니다'],
  several: () => ['it has more than one closed outline; a section has exactly one', '닫힌 윤곽이 둘 이상입니다. 단면에는 하나만 있어야 합니다'],
  hole: () => ['its outline encloses another; a section has no hole', '윤곽이 다른 윤곽을 둘러쌉니다. 단면에는 구멍이 없어야 합니다'],
};
const fmt = x => String(Number(Number(x).toPrecision(4)));
// a material's name for refusal words: [' (Name)', '(Name)'], or empty
const materialName = (doc, id) => { const m = (doc?.materials ?? []).find(x => x.id === id); return m?.name ? [` (${m.name})`, `(${m.name})`] : ['', '']; };

/**
 * The message of a refusal {code, params, path} of the CAD worker, the document reader or a Studio
 * editing operation. doc (optional) names the command or workplane at path. A refusal of an edit ends with
 * "The last valid model is kept."; options.kept false leaves that sentence out, for a caller whose own
 * sentence says what is kept (a session, project or recovery that was not opened).
 */
/** What to do when the server has no CAD worker or one of another release (cad_replay.WORKER_INSTALL), EN and KO. */
const WORKER_INSTALL = Object.freeze(['Install the CAD worker of this release (openphysics-cad-worker) with pip install "openphysics[cad]", or set OPENPHYSICS_CAD_WORKER to the path of a worker built from these sources (tools/studio_cad/build.py).',
  '이 릴리스의 CAD 작업기(openphysics-cad-worker)를 pip install "openphysics[cad]"로 설치하거나, OPENPHYSICS_CAD_WORKER에 이 소스로 지은 작업기의 경로를 지정하세요(tools/studio_cad/build.py).']);
/**
 * Why a STEP file cannot open as an assembly (cad_document_v16.md section 4.2.2), {en, ko}, as the import dialog says it
 * beside the part import, which stays open: a placement that mirrors or scales, the assembly limits, or the size.
 */
export function assemblyRefusalText({code, params = {}} = {}) {
  const p = params ?? {}, tail = [' "Chosen solids into a part" imports its solids as before.', ' "고른 솔리드를 부품으로"는 솔리드를 전처럼 가져옵니다.'];
  if (code === 'CAD_IMPORT' && IMPORT_REASONS[p.reason]) {
    const [en, ko] = IMPORT_REASONS[p.reason](p);
    return {en: `This file cannot open as an assembly: ${en}.${tail[0]}`, ko: `이 파일은 조립체로 열 수 없습니다: ${ko}.${tail[1]}`};
  }
  const words = cadRefusal({code, params: p}, null, {kept: false});
  return words ? {en: `This file cannot open as an assembly. ${words.en}`, ko: `이 파일은 조립체로 열 수 없습니다. ${words.ko}`}
    : {en: 'This file cannot open as an assembly.', ko: '이 파일은 조립체로 열 수 없습니다.'};
}

/**
 * The words of a count before meshing (POST /api/model3d/cad/count, version 16 section 21.2): {verdict, en, ko},
 * verdict 'refused' (counted over the limit, or a count that stopped past it), 'fits' (within the element limit even
 * at the margin times the count, the safety factor used here) or 'maybe' (within
 * the limit, but not at the margin). The count is the estimate's, not a mesh's; 'fits' is said of the element limit
 * only, not of meshing time, mesh quality or a run's memory. The margin is the reply's (cad_limits.ESTIMATE_FACTOR),
 * not set here. Null for a reply without a count.
 */
/**
 * Version 16 sections 21 and 21.4: what lowers a count, from the keys a count, an elements refusal, the mesher's cap and
 * the memory refusal carry: `held` where small features set the count (tetrahedra at least FEATURE_BOUND times the
 * volume term) and they are not thin walls (graded_share, where given, at least TOLERANCE_SHARE), with its sentence,
 * whose tetrahedra are "at least" where the count stopped at the limit (`whole: false`);
 * `tolerance`, where the curve tolerance is named, the sentence of a larger one (twice the present one where that is at
 * most the target size, the remedy measured on the guide's parts) and its cost. {held, tolerance}, each [en, ko] or null.
 */
export function countHint(p = {}) {
  const n = x => Number(x).toLocaleString('en-US', {maximumFractionDigits: 0}), nk = x => Number(x).toLocaleString('ko-KR', {maximumFractionDigits: 0});
  const thin = Number.isFinite(p.graded_share) && p.graded_share < TOLERANCE_SHARE;
  const bound = Number.isFinite(p.tetrahedra) && Number.isFinite(p.volume_tetrahedra) && p.volume_tetrahedra > 0
    && p.tetrahedra >= FEATURE_BOUND * p.volume_tetrahedra && !thin;
  const held = bound
    ? [` Small features (holes, fillets, thin walls) make the mesh fine: at the target size alone it would have about ${n(p.volume_tetrahedra)} tetrahedra, with them ${p.whole === false ? 'at least' : 'about'} ${n(p.tetrahedra)}, so a larger mesh size changes little.`,
      ` 작은 형상(구멍, 필렛, 얇은 벽)이 메시를 잘게 만들고 있습니다: 목표 크기만으로는 사면체가 약 ${nk(p.volume_tetrahedra)}개인데 그것들 때문에 ${p.whole === false ? '적어도' : '약'} ${nk(p.tetrahedra)}개가 되므로, 메시 크기를 키워도 거의 바뀌지 않습니다.`]
    : null;
  const tol = Number.isFinite(p.curve_tolerance_mm) && p.curve_tolerance_mm > 0 ? p.curve_tolerance_mm : null;
  if (!held || tol === null) return {held, tolerance: null};
  const mm = x => String(Number(Number(x).toPrecision(6)));
  const twice = Number.isFinite(p.h_mm) && 2 * tol <= p.h_mm;
  const which = twice ? [`, for example ${mm(2 * tol)} mm, twice the present ${mm(tol)} mm`, `. 예를 들어 지금 ${mm(tol)} mm의 두 배인 ${mm(2 * tol)} mm로 해 보세요`]
    : [`, up to the target size (now ${mm(tol)} mm)`, `. 목표 요소 크기까지 키울 수 있습니다(지금 ${mm(tol)} mm)`];
  return {held, tolerance: [` A larger curve tolerance does help${which[0]}; small fillets then get fewer pieces, so a peak stress in them reads lower.`,
    ` 곡선 허용오차를 키우면 줄어듭니다${which[1]}. 다만 작은 필렛이 더 적은 조각으로 나뉘어 그 안의 최대 응력이 낮게 나옵니다.`]};
}

export function cadMeshCount(r = {}) {
  const ok = x => Number.isFinite(x) && x > 0;
  if (!r?.ok || !ok(r.estimate) || !ok(r.limit)) return null;
  const n = x => Number(x).toLocaleString('en-US', {maximumFractionDigits: 0}), nk = x => Number(x).toLocaleString('ko-KR', {maximumFractionDigits: 0});
  const mm = x => String(Number(Number(x).toPrecision(6)));
  const at = ok(r.h_mm) ? [`At ${mm(r.h_mm)} mm${ok(r.curve_tolerance_mm) ? `, curve tolerance ${mm(r.curve_tolerance_mm)} mm` : ''}: `,
    `${mm(r.h_mm)} mm${ok(r.curve_tolerance_mm) ? `, 곡선 허용오차 ${mm(r.curve_tolerance_mm)} mm` : ''}에서: `] : ['', ''];
  const margin = ok(r.margin) ? r.margin : 1;
  const hint = countHint(r);
  // version 16 section 24: a heat or electric run is refused before meshing only past estimate_limit; between the
  // limit and it, the part is meshed to see. A run with a structure keeps structure_limit, named after the run's line
  const before = ok(r.estimate_limit) && r.estimate_limit > r.limit ? r.estimate_limit : r.limit;
  const line = countLine(r, at, n, nk, mm, margin, hint, before);
  const structure = structureLine(r, n, nk, mm, margin);
  return {...line, ...structure.keys, en: `${line.en}${structure.en}`, ko: `${line.ko}${structure.ko}`};
}

/**
 * Version 16 section 21.4: a curve tolerance the count route named (suggested_curve_tolerance_mm, or the structure's
 * pair), counted there by the server: `t` mm with `est` tetrahedra, held to `limit`. The words say whether that count
 * fits at the safety factor or only within the limit itself (then the mesh may still exceed it), and what a larger
 * tolerance costs: chords up to `t` mm off the curved faces (`cost`: said once, with the first). [en, ko], or null
 * without the pair. `structure`: the words of a run with a structure (the structure's pair).
 */
export function toleranceTryText(t, est, limit, margin, {structure = false, cost = true} = {}) {
  const ok = x => Number.isFinite(x) && x > 0;
  if (!ok(t) || !ok(est) || !ok(limit)) return null;
  const n = x => Number(x).toLocaleString('en-US', {maximumFractionDigits: 0}), nk = x => Number(x).toLocaleString('ko-KR', {maximumFractionDigits: 0});
  const mm = x => String(Number(Number(x).toPrecision(6))), m = ok(margin) ? margin : 1;
  const fits = est * m <= limit;
  const who = structure ? [` For one, a curve tolerance of ${mm(t)} mm`, ` 그런 실행에는 곡선 허용오차 ${mm(t)} mm에서`]
    : [` A larger curve tolerance helps here: ${mm(t)} mm`, ` 곡선 허용오차를 키우면 줄어듭니다: ${mm(t)} mm에서`];
  const what = fits
    ? [`${who[0]} counts about ${n(est)} tetrahedra, within ${n(limit)} even at the safety factor ${mm(m)}.`,
      `${who[1]} 사면체를 약 ${nk(est)}개로 세며, 안전 배수 ${mm(m)}을 곱해도 ${nk(limit)}개 안입니다.`]
    : [`${who[0]} counts about ${n(est)} tetrahedra, within ${n(limit)}, though with the safety factor ${mm(m)} the mesh may still exceed it.`,
      `${who[1]} 사면체를 약 ${nk(est)}개로 세어 ${nk(limit)}개 안이지만, 안전 배수 ${mm(m)}을 곱하면 메시가 넘을 수 있습니다.`];
  const price = cost
    ? [` Curved faces are then divided into chords up to ${mm(t)} mm off them, so round edges get coarser: a hole's or a fillet's radius is off by up to that, and a peak stress in a small fillet reads lower.`,
      ` 그러면 곡면을 ${mm(t)} mm까지 벗어나는 현으로 나누므로 둥근 모서리가 거칠어집니다: 구멍이나 필렛의 반지름이 그만큼까지 달라지고, 작은 필렛 안의 최대 응력이 낮게 나옵니다.`]
    : ['', ''];
  return [`${what[0]}${price[0]}`, `${what[1]}${price[1]}`];
}

/** The count's own line (cadMeshCount), against the heat and electric runs' limit and, before meshing, ``before``. */
function countLine(r, at, n, nk, mm, margin, hint, before) {
  const ok = x => Number.isFinite(x) && x > 0;
  // version 16 section 21.4: the tolerance the route named and counted, in place of the doubled example
  const named = toleranceTryText(r.suggested_curve_tolerance_mm, r.suggested_tolerance_estimate, r.limit, margin);
  const next = ok(r.suggested_h_mm) && ok(r.suggested_estimate)
    ? [` Try ${mm(r.suggested_h_mm)} mm: counted about ${n(r.suggested_estimate)} tetrahedra there, within the limit even at the safety factor ${mm(margin)}.`,
      ` ${mm(r.suggested_h_mm)} mm로 해 보세요: 그 크기에서 사면체를 약 ${nk(r.suggested_estimate)}개로 세며, 안전 배수 ${mm(margin)}을 곱해도 한도 안입니다.`]
    : named ? [`${hint.held?.[0] ?? ''}${named[0]}`, `${hint.held?.[1] ?? ''}${named[1]}`]
    : hint.tolerance ? [`${hint.held[0]}${hint.tolerance[0]}`, `${hint.held[1]}${hint.tolerance[1]}`] : ['', ''];
  const suggest = ok(r.suggested_h_mm) && ok(r.suggested_estimate) ? {suggest: r.suggested_h_mm}
    : named ? {suggestTolerance: r.suggested_curve_tolerance_mm} : {};
  if (before > r.limit && r.whole !== false && r.estimate > r.limit && r.estimate <= before)
    return {verdict: 'over', ...suggest,
      en: `${at[0]}counted about ${n(r.estimate)} tetrahedra, over the limit of ${n(r.limit)}. The count is a guess, so the part is still meshed to see; a mesh over ${n(r.limit)} is then refused, after the meshing time.${next[0]}`,
      ko: `${at[1]}사면체를 약 ${nk(r.estimate)}개로 세어 한도 ${nk(r.limit)}개를 넘습니다. 셈은 어림이므로 그래도 메시를 만들어 보며, 메시가 ${nk(r.limit)}개를 넘으면 메시 생성 시간이 지난 뒤 거부됩니다.${next[1]}`};
  if (r.whole === false || r.estimate > before) {
    // version 16 section 21.4: a larger size counted within the limit at the margin, else the curve tolerance where
    // curved surfaces set the count; section 24: past estimate_limit, which is then what was passed
    const passed = before > r.limit
      ? [`over the ${n(before)} a count may reach before meshing (the mesh itself may have ${n(r.limit)})`,
        `메시 전에 셈이 닿을 수 있는 ${nk(before)}개를 넘습니다(메시 자체의 한도는 ${nk(r.limit)}개)`]
      : [`over the limit of ${n(r.limit)}`, `한도 ${nk(r.limit)}개를 넘습니다`];
    return {verdict: 'refused', ...suggest,
      en: `${at[0]}counted ${r.whole === false ? 'at least' : 'about'} ${n(r.estimate)} tetrahedra, ${passed[0]}. The mesh would be refused.${next[0]}`,
      ko: `${at[1]}사면체를 ${r.whole === false ? '적어도' : '약'} ${nk(r.estimate)}개로 세어 ${passed[1]}. 메시는 거부됩니다.${next[1]}`};
  }
  const most = Math.ceil(r.estimate * margin);
  if (most <= r.limit)
    return {verdict: 'fits', en: `${at[0]}counted about ${n(r.estimate)} tetrahedra, limit ${n(r.limit)}. Expected to fit the element limit: even ${mm(margin)} times the count, the safety factor used here, is within it. Meshing time, mesh quality and the run's memory are checked when it runs.`,
      ko: `${at[1]}사면체를 약 ${nk(r.estimate)}개로 셉니다(한도 ${nk(r.limit)}개). 요소 한도 안에 들 것으로 봅니다: 센 수에 안전 배수 ${mm(margin)}을 곱해도 한도 안입니다. 메시 생성 시간, 메시 품질, 실행의 메모리는 실행할 때 검사합니다.`};
  // version 16 section 21.4: what lowers the count, by section 21's rule, and that meshing tells
  const lower = named ? named : hint.tolerance ? [hint.tolerance[0], hint.tolerance[1]]
    : Number.isFinite(r.tetrahedra) && Number.isFinite(r.volume_tetrahedra) ? [' A larger mesh size lowers the count.', ' 메시 크기를 키우면 셈이 줄어듭니다.'] : ['', ''];
  return {verdict: 'maybe', ...(named ? {suggestTolerance: r.suggested_curve_tolerance_mm} : {}), en: `${at[0]}counted about ${n(r.estimate)} tetrahedra, limit ${n(r.limit)}. The mesh may still exceed the element limit: with the safety factor ${mm(margin)} the count is about ${n(most)}, over the limit.${lower[0]} Generating the mesh tells for sure.`,
    ko: `${at[1]}사면체를 약 ${nk(r.estimate)}개로 셉니다(한도 ${nk(r.limit)}개). 메시가 요소 한도를 넘을 수 있습니다: 안전 배수 ${mm(margin)}을 곱하면 약 ${nk(most)}개로 한도를 넘습니다.${lower[1]} 메시를 만들어 보면 확실히 알 수 있습니다.`};
}

/**
 * Version 16 sections 21.4 and 24: what the count means for a run with a structure, whose limit (structure_limit) is
 * under the count's own, or nothing where the count times the margin is within it. A size for such a run is the
 * reply's suggested_structure_h_mm, or its suggested_h_mm where that one's count is within structure_limit at the
 * margin too (the server then gives it once). {en, ko, keys: {suggestStructure}}.
 */
function structureLine(r, n, nk, mm, margin) {
  const ok = x => Number.isFinite(x) && x > 0, none = {en: '', ko: '', keys: {}};
  const limit = r.structure_limit;
  if (!ok(limit) || !(limit < r.limit) || (r.whole !== false && r.estimate * margin <= limit)) return none;
  const own = ok(r.suggested_structure_h_mm) && ok(r.suggested_structure_estimate)
    ? [r.suggested_structure_h_mm, r.suggested_structure_estimate] : null;
  const shared = !own && ok(r.suggested_h_mm) && ok(r.suggested_estimate) && r.suggested_estimate * margin <= limit;
  const head = r.whole === false || r.estimate > limit
    ? [` A run with a structure takes at most ${n(limit)} tetrahedra and would be refused at this size.`,
      ` 구조가 든 실행은 사면체를 ${nk(limit)}개까지만 받으므로 이 크기에서는 거부됩니다.`]
    : [` A run with a structure takes at most ${n(limit)} tetrahedra: with the safety factor its mesh may exceed that.`,
      ` 구조가 든 실행은 사면체를 ${nk(limit)}개까지만 받으며, 안전 배수를 곱하면 메시가 그 수를 넘을 수 있습니다.`];
  const tail = own
    ? [` For one, try ${mm(own[0])} mm: counted about ${n(own[1])} tetrahedra there, within ${n(limit)} even at the safety factor ${mm(margin)}.`,
      ` 그런 실행에는 ${mm(own[0])} mm로 해 보세요: 그 크기에서 사면체를 약 ${nk(own[1])}개로 세며, 안전 배수 ${mm(margin)}을 곱해도 ${nk(limit)}개 안입니다.`]
    : shared ? [` ${mm(r.suggested_h_mm)} mm serves such a run too.`, ` ${mm(r.suggested_h_mm)} mm는 그런 실행에도 맞습니다.`] : null;
  // version 16 section 21.4: with no size for such a run, the structure's own named tolerance, or the count's where that
  // one fits structure_limit at the margin too (the server then gives it once); its cost is said once, with the first
  const mainTol = ok(r.suggested_curve_tolerance_mm) && ok(r.suggested_tolerance_estimate);
  const ownTol = !tail && ok(r.suggested_structure_curve_tolerance_mm) && ok(r.suggested_structure_tolerance_estimate)
    ? toleranceTryText(r.suggested_structure_curve_tolerance_mm, r.suggested_structure_tolerance_estimate, limit, margin, {structure: true, cost: !mainTol}) : null;
  const sharedTol = !tail && !ownTol && mainTol && r.suggested_tolerance_estimate * margin <= limit && !ok(r.suggested_h_mm);
  const end = tail ?? (ownTol ? ownTol : sharedTol ? [` A curve tolerance of ${mm(r.suggested_curve_tolerance_mm)} mm serves such a run too.`,
    ` 곡선 허용오차 ${mm(r.suggested_curve_tolerance_mm)} mm는 그런 실행에도 맞습니다.`] : ['', '']);
  const keys = own ? {suggestStructure: own[0]} : ownTol ? {suggestStructureTolerance: r.suggested_structure_curve_tolerance_mm} : {};
  return {en: `${head[0]}${end[0]}`, ko: `${head[1]}${end[1]}`, keys};
}

/**
 * The words of a summary name that has them (version 16 section 22.3), {en, ko}, or null for a name shown as it is:
 * the largest von Mises stress without nearly flat elements, of the model and of a body.
 */
export function cadSummaryName(name) {
  const parts = String(name).split('/');
  const what = ['Largest von Mises without nearly flat elements', '납작한 요소를 뺀 최대 폰 미제스'];
  if (parts.length === 1 && parts[0] === 'max_von_mises_without_flat_pa') return {en: what[0], ko: what[1]};
  // version 17 section 4: a modes run's frequencies by their place in the list, and its mass
  const mode = /^mode_(\d+)_hz$/.exec(parts[0]);
  if (parts.length === 1 && mode) return {en: `Frequency of mode ${mode[1]}`, ko: `모드 ${mode[1]}의 진동수`};
  // version 17 section 17.7: a buckling run's load factors by their place in the list, and the stress at the first
  const factor = /^factor_(\d+)$/.exec(parts[0]);
  if (parts.length === 1 && factor) return {en: `Buckling load factor ${factor[1]}`, ko: `좌굴 하중 배수 ${factor[1]}`};
  if (parts.length === 1 && parts[0] === 'stress_at_factor_1_pa') return {en: 'Largest stress at the first buckling load', ko: '첫 좌굴 하중에서 가장 큰 응력'};
  // version 17 section 13
  if (parts.length === 1 && parts[0] === 'contact_without_area_share')
    return {en: "Share of an electrode's current where conductors touch without an area", ko: '넓이 없이 닿은 곳을 건너는 전극 전류의 몫'};
  if (parts.length === 1 && parts[0] === 'mass_kg') return {en: 'Mass of the solved bodies', ko: '푸는 바디의 질량'};
  // version 17 section 11.8: a pair in contact's normal force, pressing area, largest pressure and largest gap
  const contact = {normal_force_n: ['contact normal force', '접촉 수직력'], area_mm2: ['pressing area', '누르는 면적'],
    max_pressure_pa: ['largest contact pressure', '최대 접촉 압력'], max_gap_mm: ['largest gap', '최대 틈']}[parts[2]];
  if (parts.length === 3 && parts[0] === 'contacts' && contact) {
    const pairWords = parts[1].replace(/^~/, '').split('|').join(' · ');
    return {en: `${pairWords}: ${contact[0]}`, ko: `${pairWords}: ${contact[1]}`};
  }
  if (parts.length === 3 && parts[0] === 'bodies' && parts[2] === 'max_von_mises_without_flat_pa')
    return {en: `${parts[1]}: largest von Mises without nearly flat elements`, ko: `${parts[1]}: ${what[1]}`};
  return null;
}

/** The first enclosure of a document (stage 8: a block around the parts), {id, body}, or null. */
function enclosureIn(doc) {
  const c = (doc?.commands ?? []).find(x => x?.op === 'enclosure');
  return c ? {id: String(c.id), body: String(c.body ?? '')} : null;
}
/** Why a model with an enclosure runs out of the worker's time, and what to do now, [en, ko]. */
const BLOCK_TIME = e => [`The model rebuilt in time before ${e.id} (the block around the parts${e.body ? `, ${e.body}` : ''}) was added: cutting the parts out of that block at every rebuild is what takes the time, not the file. For now, delete ${e.id} to go on without the block, or use a simpler part (fewer faces).`,
  `${e.id}(부품을 둘러싼 블록${e.body ? `, ${e.body}` : ''})을(를) 더하기 전에는 모델이 제때 다시 만들어졌습니다. 다시 만들 때마다 그 블록에서 부품을 잘라 내는 일이 시간을 쓰며, 파일 탓이 아닙니다. 지금은 ${e.id}을(를) 지워 블록 없이 진행하거나, 면이 더 적은 단순한 부품을 쓰세요.`];

/**
 * A refused edit's words with the edit named first (the walk of batch 13: a value typed into a form whose edit was
 * refused must not be lost without a word), {en, ko}; the refusal's own words when there is no label.
 */
export function refusedEditText(label, text) {
  if (!label?.en || !text) return text;
  return {en: `Not done: ${label.en}. ${text.en}`, ko: `하지 않음: ${label.ko ?? label.en}. ${text.ko ?? text.en}`};
}

/** What a capped list of a document holds, by its path, in a sentence's words: [en, ko] (the walk of batch 13). */
const LIST_WORDS = [
  [/^\/conditions$/, 'A model takes at most %L conditions', '한 모델에는 조건이 %L개까지 들어갑니다'],
  [/^\/conditions\/\d+\/faces$/, 'A condition takes at most %L faces', '조건 하나에는 면이 %L개까지 들어갑니다'],
  [/^\/commands\/\d+\/edges$/, 'A fillet or chamfer takes at most %L edges', '필렛이나 모따기 하나에는 모서리가 %L개까지 들어갑니다'],
  [/^\/commands\/\d+\/faces$/, 'A face edit or draft takes at most %L faces', '면 편집이나 구배 하나에는 면이 %L개까지 들어갑니다'],
  [/^\/commands\/\d+\/open$/, 'A shell takes at most %L open faces', '셸 하나에는 열린 면이 %L개까지 들어갑니다'],
  [/^\/commands\/\d+\/features$/, 'A pattern takes at most %L features', '패턴 하나에는 형상이 %L개까지 들어갑니다'],
  [/^\/commands\/\d+\/sections$/, 'A loft takes at most %L sections', '로프트 하나에는 단면이 %L개까지 들어갑니다'],
  [/^\/interfaces$/, 'A model takes at most %L touching-body settings', '한 모델에는 맞닿은 바디 설정이 %L개까지 들어갑니다'],
  [/^\/materials$/, 'A model takes at most %L materials', '한 모델에는 재료가 %L개까지 들어갑니다'],
  [/^\/bodies$/, 'A model takes at most %L body settings', '한 모델에는 바디 설정이 %L개까지 들어갑니다'],
  [/^\/commands$/, 'A model takes at most %L features', '한 모델에는 형상이 %L개까지 들어갑니다'],
  [/^\/studies$/, 'A model takes at most %L studies', '한 모델에는 스터디가 %L개까지 들어갑니다'],
  [/^\/workplanes$/, 'A model takes at most %L workplanes', '한 모델에는 작업 평면이 %L개까지 들어갑니다'],
];
/** The condition kinds whose value is a total over their faces: two of them joined would carry one total, not two. */
export const TOTAL_CONDITION_KINDS = Object.freeze(['force']);
/**
 * Conditions of `doc` with the same kind and values, which could be one condition: [{ids, kind}], at most three groups.
 * A kind given as a total over its faces (TOTAL_CONDITION_KINDS) is never offered: two forces of 100 N joined would be
 * 100 N in all.
 */
export function joinableConditions(doc, faceLimit = 128) {
  const groups = new Map();
  for (const c of doc?.conditions ?? []) {
    if (TOTAL_CONDITION_KINDS.includes(c.kind)) continue;
    const {id, faces, unresolved, ...rest} = c;
    const key = JSON.stringify(Object.keys(rest).sort().map(k => [k, rest[k]]));
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key).push(c);
  }
  return [...groups.values()].filter(g => g.length > 1 && g.reduce((n, c) => n + (c.faces?.length ?? 0), 0) <= faceLimit)
    .slice(0, 3).map(g => ({ids: g.map(c => c.id), kind: g[0].kind}));
}
/** The words of a list over its limit: the count, the limit and, for the conditions, those that could be joined. */
export function listLimitWords(path, count, limit, doc = null) {
  const row = LIST_WORDS.find(([re]) => re.test(path ?? ''));
  const head = row ? [row[1], row[2]].map(t => t.replace('%L', String(limit))) : [`This list takes at most ${limit} entries`, `이 목록에는 항목이 ${limit}개까지 들어갑니다`];
  let en = `${head[0]}; this change would make ${count}.`, ko = `${head[1]}. 이 변경으로 ${count}개가 됩니다.`;
  // the walk of batch 13, tried on three NIST parts: two fillets split anyhow were refused where the second met edges the
  // first had changed, two that kept the edges meeting at a corner together replayed; with many rounds meeting, even a
  // split can be refused or take past the rebuild's time, so the words promise nothing
  if (/^\/commands\/\d+\/edges$/.test(path ?? '')) {
    en += ` Split them into fillets of up to ${limit} edges, keeping edges that meet at a corner in the same fillet: a later fillet meets the edges an earlier one changed and can be refused there. Where many rounds meet, a split can still be refused or take too long; rounding such a part in its own CAD program before export may be the surer way.`;
    ko += ` 모서리 ${limit}개 이하의 필렛 여러 개로 나누되, 한 꼭짓점에서 만나는 모서리는 같은 필렛에 넣으세요. 뒤의 필렛은 앞의 필렛이 바꾼 모서리를 만나 그곳에서 거부될 수 있습니다. 라운드가 많이 만나는 곳에서는 나눠도 거부되거나 너무 오래 걸릴 수 있으니, 그런 부품은 원래 CAD 프로그램에서 라운드를 넣고 내보내는 편이 확실할 수 있습니다.`;
  }
  if (/^\/conditions$/.test(path ?? '')) {
    const join = joinableConditions(doc);
    if (join.length) {
      const kw = k => CONDITION_KINDS[k] ?? ELECTRIC_KINDS[k] ?? STRUCTURAL_KINDS[k] ?? [k, k];
      const list = join.map(g => `${g.ids.join(', ')} (${kw(g.kind)[0]})`).join('; '), listKo = join.map(g => `${g.ids.join(', ')}(${kw(g.kind)[1]})`).join('; ');
      en += ` These have the same kind and values and could each be one condition: ${list}. For each group, delete all but one of its conditions, then select all the group's faces and apply the same values again.`;
      ko += ` 다음은 종류와 값이 같아 묶음마다 조건 하나로 합칠 수 있습니다: ${listKo}. 묶음마다 조건 하나만 남기고 지운 뒤, 그 묶음의 면을 모두 골라 같은 값으로 다시 적용하세요.`;
    } else {
      en += ' Delete a condition that is not needed, or give faces with the same kind and values one condition; not forces: a force is the total over its faces, so two joined would carry one total.';
      ko += ' 필요 없는 조건을 지우거나, 종류와 값이 같은 면들을 조건 하나로 주세요. 힘은 예외입니다: 힘은 그 면들 전체에 걸리는 합이라 둘을 합치면 합이 하나만 걸립니다.';
    }
  }
  return [en, ko];
}

export function cadRefusal({code, params = {}, path = null} = {}, doc = null, {kept: keptModel = true, during = null, h_mm = null, study = null} = {}) {
  const p = params ?? {}, at = cadPathSubject(doc, path);
  // the kind of the study the refused run or estimate was for (`study`, its object or ID, else the refusal's own study):
  // a buckling study takes no first order and has its own words for a pair in contact (cad_document_v17.md section 17)
  const studyKind = (study && typeof study === 'object' ? study : (doc?.studies ?? []).find(x => x?.id === (study ?? p.study)))?.kind ?? null;
  const where = at ? [` (${at.en})`, ` (${at.ko})`] : ['', ''];
  // a worker refusal: where Studio found the worker, or looked (params.worker, from GET /api/model3d/cad/worker)
  const found = p.worker ? (w => [` ${w.en}`, ` ${w.ko}`])(workerWhere(p.worker)) : ['', ''];
  const reason = (table, key) => table[key] ?? [String(key ?? 'unknown reason'), String(key ?? '알 수 없는 이유')];
  const pair = (en, ko, kept = true) => (kept && keptModel ? {en: `${en} ${KEPT[0]}`, ko: `${ko} ${KEPT[1]}`} : {en, ko});
  switch (code) {
    case 'CAD_PLANE_FACE': {
      // version 8: a direction's or an axis's face (cad_document_v8.md section 3)
      const dir = /^\/commands\/(\d+)\/(direction|axis)\/face$/.exec(path ?? '');
      const face = p.face ?? (dir ? doc?.commands?.[Number(dir[1])]?.[dir[2]]?.face
        : doc && path ? doc.workplanes?.[Number(/\/workplanes\/(\d+)/.exec(path)?.[1])]?.on_face : null);
      const f = face ? ` ${face}` : '';
      const role = face ? ROLE_WORDS[faceRole(doc, face)] : null;
      if (dir) {
        const axis = dir[2] === 'axis', c = doc?.commands?.[Number(dir[1])];
        const [en, ko] = role ?? (axis
          ? ['only a face on a cylinder or a cone has an axis (a planar face has none), and a face group only when all its faces share it',
            '원기둥면이나 원뿔면만 축이 있고(평면에는 없음), 면 묶음은 모든 면의 축이 같을 때만 축이 됩니다']
          : ['only a planar face (its outward normal) or a face on a cylinder or a cone (its axis) gives a direction, and a face group only when all its faces give the same one',
            '평면(바깥 법선)이나 원기둥면·원뿔면(축)만 방향이 되고, 면 묶음은 모든 면의 방향이 같을 때만 방향이 됩니다']);
        const what = axis ? ['axis', '축'] : ['direction', '방향'];
        return pair(`Face${f} cannot give the ${what[0]} of ${c?.id ?? 'the pattern'}: ${en}. Pick another face, or a plane and one of its axes.`,
          `면${f}은(는) ${c?.id ?? '패턴'}의 ${what[1]}이 될 수 없습니다: ${ko}. 다른 면을 고르거나 평면과 그 축을 고르세요.`);
      }
      if (role) return pair(`Face${f} cannot host a sketch${where[0]}: ${role[0]}. Pick a face of the original feature, or a built-in or explicit plane.`,
        `면${f}에는 스케치를 놓을 수 없습니다${where[1]}: ${role[1]}. 원래 형상의 면이나 기본·명시 평면을 고르세요.`);
      return pair(`Face${f} cannot host a sketch${where[0]}: only planar extrusion caps and sides, revolve caps (under 360 degrees) and hole floors can. Pick one of those, or a built-in or explicit plane.`,
        `면${f}에는 스케치를 놓을 수 없습니다${where[1]}. 평면인 돌출 끝면·옆면, 360도 미만 회전의 끝면, 구멍 바닥면만 스케치 평면이 됩니다. 이 중 하나나 기본·명시 평면을 고르세요.`);
    }
    case 'CAD_REF_UNRESOLVED': {
      // stage 14 (version 16 section 9): the conditions whose faces the change removes, with no path
      const gone = !path ? unresolvedConditionsText(p, doc) : null;
      if (gone) return gone;
      if (/\/on_face$/.test(path ?? '')) {
        const plane = doc?.workplanes?.[Number(/\/workplanes\/(\d+)/.exec(path)[1])];
        const users = (doc?.commands ?? []).filter(c => c.op === 'sketch' && plane && c.plane === plane.id).map(c => c.id);
        const face = plane?.on_face ?? p.face ?? '';
        return pair(`This edit leaves workplane ${plane?.id ?? ''} without its face ${face}. Move ${users.length ? 'sketch ' + list(users) : 'its sketches'} to another plane first.`.replace(/ {2,}/g, ' '),
          `이 편집을 하면 작업 평면 ${plane?.id ?? ''}이(가) 놓인 면 ${face}이(가) 사라집니다. 먼저 ${users.length ? '스케치 ' + list(users) + '을(를)' : '이 평면의 스케치를'} 다른 평면으로 옮기세요.`.replace(/ {2,}/g, ' '));
      }
      const ef = /^\/commands\/(\d+)\/edges\/(\d+)\/faces\/(\d+)$/.exec(path ?? '');
      if (ef) {
        const c = doc?.commands?.[Number(ef[1])], e = c?.edges?.[Number(ef[2])], f = e?.faces?.[Number(ef[3])] ?? p.face ?? '';
        return pair(`Edge ${e?.id ?? ''} of ${c?.id ?? 'the feature'} names face ${f}, which the model before ${c?.id ?? 'it'} no longer has. Pick the edge again, or delete it from ${c?.id ?? 'the feature'}.`.replace(/ {2,}/g, ' '),
          `${c?.id ?? '형상'}의 모서리 ${e?.id ?? ''}이(가) 가리키는 면 ${f}이(가) ${c?.id ?? '이 형상'} 앞의 모델에 더 이상 없습니다. 모서리를 다시 고르거나 ${c?.id ?? '형상'}에서 빼세요.`.replace(/ {2,}/g, ' '));
      }
      const face = p.face ? ` ${p.face}` : '';
      return pair(`Face${face} has no unique name (it was split or merged by a later feature), so it cannot be used here${where[0]}.`,
        `면${face}은(는) 이름이 하나로 정해지지 않아(뒤의 형상이 나누거나 합침) 여기에 쓸 수 없습니다${where[1]}.`);
    }
    case 'CAD_SKETCH_CONSTRAINTS': {
      if (p.degrees_of_freedom === undefined && !p.free && !p.conflicting && !p.redundant)
        return pair(`The sketch is not fully and consistently constrained${where[0]}.`, `스케치가 완전하고 모순 없이 구속되지 않았습니다${where[1]}.`);
      const d = cadDiagnostics(p);
      return pair(`A feature can only use a fully constrained sketch. ${d.en}`, `형상은 완전히 구속된 스케치만 쓸 수 있습니다. ${d.ko}`);
    }
    case 'CAD_SKETCH_OPEN':
      return pair(`The sketch curves must form closed loops${where[0]}: every curve end meets exactly one other.`, `스케치 곡선이 닫힌 고리를 이뤄야 합니다${where[1]}. 곡선 끝점마다 다른 곡선 하나와 만나야 합니다.`);
    case 'CAD_SKETCH_PROFILE':
      return pair(`The sketch loops cross or touch${where[0]}.`, `스케치 고리가 서로 교차하거나 닿습니다${where[1]}.`);
    case 'CAD_SKETCH_REUSED':
      return pair(`Sketch ${p.sketch ?? ''} is already used by another feature${where[0]}; each sketch is used by one feature.`.replace('  ', ' '),
        `스케치 ${p.sketch ?? ''}은(는) 이미 다른 형상이 쓰고 있습니다${where[1]}. 스케치 하나는 형상 하나만 쓸 수 있습니다.`.replace('  ', ' '));
    case 'CAD_FEATURE_ORDER':
      return pair(`${at ? capital(at.en) : 'A command'} would come before an entity it refers to${p.refers_to ? ' (' + p.refers_to + ')' : ''}. Features can only use what earlier commands make.`,
        `${at ? at.ko : '명령'}이(가) 참조하는 항목${p.refers_to ? '(' + p.refers_to + ')' : ''}보다 앞에 오게 됩니다. 형상은 앞선 명령이 만든 것만 쓸 수 있습니다.`);
    case 'CAD_FEATURE_IN_USE': {
      const deps = p.dependents ?? [];
      // version 13 (cad_document_v13.md section 6): a part definition or an instance that something names
      if (p.part || p.instance) {
        const what = p.part ? [`Part ${p.part}`, `부품 ${p.part}`] : [`Instance ${p.instance}`, `인스턴스 ${p.instance}`];
        return pair(`${what[0]} is used by ${deps.length ? list(deps) : 'another item'}. Delete or change ${deps.length === 1 ? 'it' : 'them'} first.`,
          `${what[1]}을(를) ${deps.length ? list(deps) : '다른 항목'}이(가) 쓰고 있습니다. 먼저 그것을 지우거나 바꾸세요.`);
      }
      // version 12 (cad_document_v12.md section 7): what a sweep names; dependents are sweeps
      const sweeps = deps.length && deps.every(d => (doc?.studies ?? []).some(x => x.id === d && x.kind === 'sweep'));
      if (sweeps) {
        const what = p.dimension ? [`Dimension ${p.dimension}`, `치수 ${p.dimension}`] : p.study ? [`Study ${p.study}`, `스터디 ${p.study}`]
          : p.material ? [`Material ${p.material}`, `재료 ${p.material}`] : p.condition ? [`Condition ${p.condition}`, `조건 ${p.condition}`]
          : p.body ? [`The settings of ${p.body}`, `${p.body}의 설정`] : p.feature ? [`Feature ${p.feature}`, `형상 ${p.feature}`]
          : [at ? capital(at.en) : 'This item', at ? at.ko : '이 항목'];
        return pair(`${what[0]} is what sweep ${list(deps)} ${deps.length === 1 ? 'varies or runs' : 'vary or run'}. Change or delete ${deps.length === 1 ? 'that sweep' : 'those sweeps'} first.`,
          `${what[1]}은(는) 훑기 ${list(deps)}이(가) 바꾸거나 실행하는 대상입니다. 먼저 그 훑기를 바꾸거나 지우세요.`);
      }
      // version 11: a study that a thermo-structural study's heat names
      if (p.study) {
        const st = (doc?.studies ?? []).find(x => x.id === p.study), name = st?.name ? ` (${st.name})` : '', kname = st?.name ? `(${st.name})` : '';
        return pair(`Study ${p.study}${name} is the heat solve of ${deps.length ? list(deps) : 'a thermo-structural study'}. Choose another heat study for ${deps.length === 1 ? 'it' : 'them'} first.`,
          `스터디 ${p.study}${kname}은(는) ${deps.length ? list(deps) : '열-구조 스터디'}의 열해석입니다. 먼저 ${deps.length === 1 ? '그 스터디' : '그 스터디들'}의 열 스터디를 바꾸세요.`);
      }
      if (p.material) {
        const m = (doc?.materials ?? []).find(x => x.id === p.material), name = m?.name ? ` (${m.name})` : '', kname = m?.name ? `(${m.name})` : '';
        return pair(`Material ${p.material}${name} is assigned to ${deps.length ? list(deps) : 'a body'}. Give ${deps.length === 1 ? 'it' : 'them'} another material first.`,
          `재료 ${p.material}${kname}을(를) ${deps.length ? list(deps) : '바디'}에 쓰고 있습니다. 먼저 다른 재료로 바꾸세요.`);
      }
      return pair(`${at ? capital(at.en) : 'This feature'} is used by ${deps.length ? list(deps) : 'a later command'}. Delete or change ${deps.length === 1 ? 'it' : 'them'} first, from the end of the chain.`,
        `${at ? at.ko : '이 형상'}을(를) ${deps.length ? list(deps) : '뒤의 명령'}이(가) 참조합니다. 참조하는 쪽부터 먼저 삭제하거나 바꾸세요.`);
    }
    case 'CAD_REVOLVE': {
      const [en, ko] = p.reason ? reason(REVOLVE_REASONS, p.reason) : REVOLVE_REASONS.any;
      return pair(`The revolve cannot be built${where[0]}: ${en}.`, `회전 형상을 만들 수 없습니다${where[1]}: ${ko}.`);
    }
    case 'CAD_HOLE': {
      const [en, ko] = p.reason ? reason(HOLE_REASONS, p.reason) : HOLE_REASONS.any;
      return pair(`The hole cannot be made${where[0]}: ${en}.`, `구멍을 만들 수 없습니다${where[1]}: ${ko}.`);
    }
    case 'CAD_BOOLEAN': {
      const [en, ko] = reason(REASONS, p.reason);
      return pair(`The operation is refused${where[0]}: ${en}. Each body must stay one connected solid.`, `연산을 할 수 없습니다${where[1]}: ${ko}. 바디는 하나로 이어진 입체여야 합니다.`);
    }
    case 'CAD_EXTRUDE':
      return pair(`The extrusion cannot be built${where[0]}.`, `돌출 형상을 만들 수 없습니다${where[1]}.`);
    case 'CAD_IMPORT': {
      const [en, ko] = IMPORT_REASONS[p.reason]?.(p, doc) ?? [`the reason is ${p.reason ?? 'unknown'}`, `이유: ${p.reason ?? '알 수 없음'}`];
      // a file that cannot be added changes nothing; an import that cannot be made keeps the last model
      const adding = ['encoding', 'size', 'format'].includes(p.reason);
      // stage 7c section 1.4: a replacement refused because its imports would read other solids
      if (p.import && ['item', 'renumbered'].includes(p.reason))
        return pair(`This STEP file cannot replace the old one: ${en}.`, `이 STEP 파일로 이전 파일을 바꿀 수 없습니다: ${ko}.`, false);
      // the walk of batch 13: a solid the kernel's check fails and the import's repair does not mend names its file, not
      // the feature or the checker; an IGES file is sent to STEP, which usually says more about how the faces join
      if (p.reason === 'invalid') {
        const n = /^\/commands\/(\d+)$/.exec(path ?? ''), c = n ? doc?.commands?.[Number(n[1])] : null;
        const file = c?.op === 'import' ? (doc?.files ?? []).find(f => f.id === c.file)?.name : null;
        const iges = /\.(igs|iges)$/i.test(file ?? '');
        const head = file ? [`The solid in ${file} cannot be imported`, `${file}의 솔리드를 가져올 수 없습니다`] : ['The solid cannot be imported', '솔리드를 가져올 수 없습니다'];
        return pair(`${head[0]}: it fails the CAD kernel's check, and the import's own repair (closing gaps up to 0.001 mm) does not fix it. ${iges
          ? 'Save the part as STEP from its CAD program and import that: a STEP file usually says more about how the faces join.'
          : 'Export it again from its CAD program, for example as a single solid.'}`,
          `${head[1]}. CAD 커널의 검사를 통과하지 못하고, 가져오기의 복구(0.001 mm까지의 틈 메우기)로도 고쳐지지 않습니다. ${iges
          ? '원래 CAD 프로그램에서 부품을 STEP으로 저장해 그 파일을 가져오세요. STEP 파일은 대개 면이 어떻게 이어지는지를 더 자세히 담습니다.'
          : '원래 CAD 프로그램에서 다시 내보내 보세요. 예를 들어 솔리드 하나로 내보내세요.'}`);
      }
      // a file that cannot be added may be STEP, IGES or neither (cad_document_v16.md section 3)
      return pair(`${adding ? 'This file cannot be added' : `The import cannot be made${where[0]}`}: ${en}.`,
        `${adding ? '이 파일을 더할 수 없습니다' : `가져오기를 할 수 없습니다${where[1]}`}: ${ko}.`, !adding);
    }
    case 'CAD_EDGE': {
      const [en, ko] = EDGE_REASONS[p.reason]?.(p) ?? [String(p.reason ?? 'unknown reason'), String(p.reason ?? '알 수 없는 이유')];
      return pair(`${at ? capital(at.en) : 'This edge'} cannot be used: ${en}.`, `${at ? at.ko : '이 모서리'}을(를) 쓸 수 없습니다: ${ko}.`);
    }
    case 'CAD_FILLET':
    case 'CAD_CHAMFER':
    case 'CAD_FACE_EDIT': {
      const what = {CAD_FILLET: ['round', '필렛'], CAD_CHAMFER: ['bevel', '모따기'], CAD_FACE_EDIT: ['face edit', '면 편집']}[code];
      const subject = at ? [capital(at.en), at.ko] : [`The ${what[0]}`, what[1]];
      if (p.reason === 'too_large') {
        const unit = doc?.unit ?? 'mm', k = CAD_UNITS[unit] ?? 1;
        const max = Number.isFinite(p.max_mm) && p.max_mm > 0 ? `${Number((p.max_mm / k).toPrecision(3))} ${unit}` : null;
        return pair(`${subject[0]} does not fit: the radius is too large for the faces around an edge. ${max ? `Use a radius of at most ${max}.` : 'Use a smaller radius.'}`,
          `${subject[1]}이(가) 들어가지 않습니다: 모서리 둘레 면에 비해 반지름이 너무 큽니다. ${max ? `반지름을 ${max} 이하로 하세요.` : '반지름을 줄이세요.'}`);
      }
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces'}. Change its size or its ${code === 'CAD_FACE_EDIT' ? 'faces' : 'edges'}.`,
          `${subject[1]}을(를) 하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다'}. 크기나 ${code === 'CAD_FACE_EDIT' ? '면' : '모서리'}을(를) 바꾸세요.`);
      // kernel: the kernel's message is for the log and the details view, not this sentence
      const hint = code === 'CAD_FACE_EDIT'
        ? ['the faces cannot be moved or removed there (an offset may leave no room inside the body, or the neighbouring faces cannot close the gap). Try a smaller distance or other faces',
          '그 자리에서 면을 옮기거나 지울 수 없습니다(오프셋이 바디 안에 공간을 남기지 않거나, 이웃 면이 틈을 메우지 못함). 거리를 줄이거나 다른 면을 고르세요']
        : ['the CAD kernel cannot build it on these edges. Try another size, or fewer edges at a time',
          'CAD 커널이 이 모서리에서 만들지 못합니다. 크기를 바꾸거나 모서리를 나눠서 해 보세요'];
      return pair(`${subject[0]} is refused: ${hint[0]}.`, `${subject[1]}을(를) 할 수 없습니다: ${hint[1]}.`);
    }
    case 'CAD_SWEEP': {
      const c = doc?.commands?.[Number(/^\/commands\/(\d+)/.exec(path ?? '')?.[1])];
      const name = c?.op === 'sweep' && c.id ? c.id : null, u = doc?.unit ?? 'mm';
      const subject = name ? [`Sweep ${name}`, `스윕 ${name}`] : ['The sweep', '스윕'];
      if (p.reason === 'path') {
        const [en, ko] = (SWEEP_PATH[p.cause] ?? SWEEP_PATH.several)(p);
        const s = c?.path?.sketch;
        return pair(`${subject[0]} cannot use ${s ? 'sketch ' + s : 'its path sketch'} as a path: ${en}.`, `${subject[1]}은(는) ${s ? '스케치 ' + s + '을(를)' : '경로 스케치를'} 경로로 쓸 수 없습니다: ${ko}.`);
      }
      if (p.reason === 'corner')
        return pair(`${subject[0]} needs a smooth path: at ${p.point ? 'point ' + p.point : 'a joint'} two path curves meet at ${Number.isFinite(p.angle) ? fmt(p.angle) + ' degrees' : 'an angle'}. Make them tangent (a tangent constraint, or an arc between them).`,
          `${subject[1]}에는 매끄러운 경로가 필요합니다: ${p.point ? '점 ' + p.point + '에서' : '이음점에서'} 두 경로 곡선이 ${Number.isFinite(p.angle) ? fmt(p.angle) + '도로' : '각을 이루며'} 만납니다. 접선 구속이나 사이의 원호로 접하게 하세요.`);
      if (p.reason === 'start') {
        const [en, ko] = (SWEEP_START[p.cause] ?? SWEEP_START.off_plane)(p);
        return pair(`${subject[0]} cannot start: ${en}.`, `${subject[1]}을(를) 시작할 수 없습니다: ${ko}.`);
      }
      if (p.reason === 'helix') {
        const [en, ko] = (SWEEP_HELIX[p.cause] ?? SWEEP_HELIX.plane)(p, u);
        return pair(`${subject[0]} cannot follow its helix: ${en}.`, `${subject[1]}은(는) 나선을 따라갈 수 없습니다: ${ko}.`);
      }
      if (p.reason === 'self_intersection') {
        if (Number.isFinite(p.radius) && Number.isFinite(p.extent))
          return pair(`${subject[0]} would fold onto itself: the bend${p.curve ? ' ' + p.curve : ''} has a radius of ${fmt(p.radius)} ${u}, and the profile reaches ${fmt(p.extent)} ${u} toward its centre. Use a larger bend radius or a smaller profile.`,
            `${subject[1]}이(가) 스스로 겹칩니다: 굽힘${p.curve ? ' ' + p.curve : ''}의 반지름은 ${fmt(p.radius)} ${u}인데 단면이 중심 쪽으로 ${fmt(p.extent)} ${u}까지 뻗습니다. 굽힘 반지름을 키우거나 단면을 줄이세요.`);
        return pair(`${subject[0]} would meet itself. Change the path or the profile.`, `${subject[1]}이(가) 스스로 만납니다. 경로나 단면을 바꾸세요.`);
      }
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces'}. Change the path, the profile or the operation.`,
          `${subject[1]}을(를) 하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다'}. 경로, 단면, 연산을 바꾸세요.`);
      return pair(`${subject[0]} is refused: the CAD kernel cannot build it along this path. Try another path or profile.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 이 경로를 따라 만들지 못합니다. 다른 경로나 단면으로 해 보세요.`);
    }
    case 'CAD_LOFT': {
      const c = doc?.commands?.[Number(/^\/commands\/(\d+)/.exec(path ?? '')?.[1])];
      const name = c?.op === 'loft' && c.id ? c.id : null;
      const subject = name ? [`Loft ${name}`, `로프트 ${name}`] : ['The loft', '로프트'];
      if (p.reason === 'section') {
        const [en, ko] = (LOFT_SECTION[p.cause] ?? LOFT_SECTION.none)(p);
        return pair(`${p.sketch ? 'Sketch ' + p.sketch : 'A section'} cannot be a section of ${name ?? 'the loft'}: ${en}.`,
          `${p.sketch ? '스케치 ' + p.sketch + '은(는)' : '단면은'} ${name ?? '로프트'}의 단면이 될 수 없습니다: ${ko}.`);
      }
      if (p.reason === 'order')
        return pair(`${subject[0]} is refused: its sections do not follow one another along the loft. Put them in order from one end to the other.`,
          `${subject[1]}을(를) 할 수 없습니다: 단면이 로프트를 따라 차례로 놓여 있지 않습니다. 한쪽 끝부터 차례로 놓으세요.`);
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces'}. Change the sections or the operation.`,
          `${subject[1]}을(를) 하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다'}. 단면이나 연산을 바꾸세요.`);
      return pair(`${subject[0]} is refused: the CAD kernel cannot skin these sections (neighbouring sections on one plane, for example). Move or change a section.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 이 단면들로 면을 만들지 못합니다(예: 이웃 단면이 한 평면 위). 단면을 옮기거나 바꾸세요.`);
    }
    case 'CAD_SHELL': {
      const subject = at ? [capital(at.en), at.ko] : ['The shell', '셸'];
      if (p.reason === 'too_thick')
        return pair(`${subject[0]} leaves no room inside the body: the wall is too thick. Use a thinner wall.`,
          `${subject[1]}의 벽이 너무 두꺼워 바디 안에 공간이 남지 않습니다. 벽을 얇게 하세요.`);
      if (p.reason === 'body')
        return pair(`Open face ${p.face ?? ''} is on another body than ${at ? at.en : 'the shell'}. Pick faces of its own body.`.replace(/ {2,}/g, ' '),
          `열린 면 ${p.face ?? ''}이(가) ${at ? at.ko : '셸'}과(와) 다른 바디에 있습니다. 같은 바디의 면을 고르세요.`.replace(/ {2,}/g, ' '));
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces'}. Change the thickness or the open faces.`,
          `${subject[1]}을(를) 하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다'}. 두께나 열린 면을 바꾸세요.`);
      const faces = Array.isArray(p.faces) && p.faces.length ? [` near ${list(p.faces)}`, ` ${list(p.faces)} 근처에서`] : ['', ''];
      return pair(`${subject[0]} is refused: the CAD kernel cannot offset the walls${faces[0]}. Try another thickness or other open faces.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이${faces[1]} 벽을 오프셋하지 못합니다. 두께나 열린 면을 바꿔 보세요.`);
    }
    case 'CAD_PATTERN': {
      const subject = at ? [capital(at.en), at.ko] : ['The pattern', '패턴'];
      if (p.reason === 'limit') {
        const n = Number.isInteger(p.applications) ? p.applications : null, limit = p.limit ?? PATTERN_LIMIT;
        return pair(`The patterns of a model make at most ${limit} feature copies together${n ? `, and with ${at ? at.en : 'this pattern'} they would make ${n}` : ''}. Lower a count, or repeat fewer features.`,
          `한 모델의 패턴은 모두 합쳐 형상 복사본을 ${limit}개까지 만드는데${n ? `, ${at ? at.ko + '까지 더하면' : '이 패턴까지 더하면'} ${n}개가 됩니다` : ' 이를 넘습니다'}. 개수를 줄이거나 반복할 형상을 줄이세요.`);
      }
      if (p.reason === 'feature') {
        const [en, ko] = (PATTERN_CAUSES[p.cause] ?? PATTERN_CAUSES.kind)(p.feature ?? 'This feature');
        return pair(`${en}.`, `${ko}.`);
      }
      const [ce, ck] = copyWords(p);
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} is refused: ${ce} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces (a joined copy must touch the body)'}. Change the spacing, angle or count.`,
          `${subject[1]}을(를) 할 수 없습니다: ${ck}을(를) 더하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다(합치는 복사본은 바디에 닿아야 합니다)'}. 간격·각도·개수를 바꾸세요.`);
      return pair(`${subject[0]} is refused: the CAD kernel cannot apply ${ce}. Change the spacing, angle or count.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 ${ck}을(를) 적용하지 못합니다. 간격·각도·개수를 바꾸세요.`);
    }
    // version 16 sections 5 and 6 (stage 8c, 8d): clean-up and region features, at /commands/<i> with params.reason
    case 'CAD_REPAIR': {
      const subject = at ? [capital(at.en), at.ko] : ['The repair', '수리'];
      if (p.reason === 'unsupported') {
        const key = {short_edge_mm: ['the short-edge length', '짧은 모서리 길이'], sliver_mm: ['the sliver width', '얇은 면 너비']}[p.key] ?? [String(p.key ?? 'a size'), String(p.key ?? '크기')];
        const tol = Number.isFinite(p.tolerance_mm) ? [` of ${fmt(p.tolerance_mm)} mm`, `(${fmt(p.tolerance_mm)} mm)`] : ['', ''];
        return pair(`${subject[0]} is refused: ${key[0]}${Number.isFinite(p.value) ? ` ${fmt(p.value)} mm` : ''} is more than the body's tolerance${tol[0]}. In this version short edges and slivers are healed only at the body's own tolerance; use at most that, or leave it empty.`,
          `${subject[1]}을(를) 할 수 없습니다: ${key[1]}${Number.isFinite(p.value) ? ` ${fmt(p.value)} mm` : ''}이(가) 바디의 허용오차${tol[1]}보다 큽니다. 이 버전에서는 짧은 모서리와 얇은 면을 바디의 허용오차 안에서만 고칩니다. 그 이하로 하거나 비워 두세요.`);
      }
      if (p.reason === 'open') {
        // measured_on "import": the kernel could not measure the repaired body, so the figures are the imported body's
        const before = p.measured_on === 'import' ? ['; measured before the repair', ', 수리 전에 잰 값'] : ['', ''];
        const edges = Number.isInteger(p.free_edges) ? [` (${p.free_edges} free edge${p.free_edges === 1 ? '' : 's'}${Number.isFinite(p.largest_gap_mm) ? `, the largest gap ${fmt(p.largest_gap_mm)} mm` : ''}${before[0]})`, `(자유 모서리 ${p.free_edges}개${Number.isFinite(p.largest_gap_mm) ? `, 가장 큰 틈 ${fmt(p.largest_gap_mm)} mm` : ''}${before[1]})`] : ['', ''];
        const est = Number.isFinite(p.repairable_at_mm) ? [` Sewing at a gap of about ${fmt(p.repairable_at_mm)} mm may close it (an estimate).`, ` 틈 약 ${fmt(p.repairable_at_mm)} mm로 꿰매면 닫힐 수 있습니다(추정).`]
          : [' Its free edges do not pair up; turn on "Cover missing faces" to close a hole with a new face.', ' 자유 모서리가 짝을 이루지 않습니다. 구멍을 새 면으로 닫으려면 "빠진 면 덮기"를 켜세요.'];
        return pair(`${subject[0]} leaves the body open${edges[0]}.${est[0]}`, `${subject[1]} 뒤에도 바디가 열려 있습니다${edges[1]}.${est[1]}`);
      }
      // section 5.1: "volume" when the result is closed and valid but encloses no volume
      if (p.reason === 'invalid' && (p.checks ?? []).includes('volume'))
        return pair(`${subject[0]} closes the body but it encloses no volume${Number.isFinite(p.volume_mm3) ? ` (${fmt(p.volume_mm3)} mm³)` : ''}, so it is not a solid. The faces may not form one closed region; fix the part in the CAD program that wrote it.`,
          `${subject[1]}로 바디는 닫히지만 감싼 부피가 없어${Number.isFinite(p.volume_mm3) ? `(${fmt(p.volume_mm3)} mm³)` : ''} 솔리드가 아닙니다. 면들이 닫힌 영역 하나를 이루지 않을 수 있습니다. 부품을 쓴 CAD 프로그램에서 고치세요.`);
      // the sewn body fails the kernel's check (checks, e.g. "smlib", with the kernel's message); a sewn gap's tolerance is
      // excused only up to a bound (Q14), so a wide gap can still fail
      if (p.reason === 'invalid')
        return pair(`${subject[0]} gives a body that fails the kernel's validity check${p.checks?.length ? ' (' + list(p.checks) + ')' : ''}. A gap sewn this wide leaves edges the check does not accept; try a smaller gap or Cover missing faces, or fix the part in the CAD program that wrote it.`,
          `${subject[1]}의 결과 바디가 커널의 유효성 검사${p.checks?.length ? '(' + list(p.checks) + ')' : ''}를 통과하지 못합니다. 이렇게 넓은 틈을 꿰매면 검사가 받지 않는 모서리가 남습니다. 틈을 줄이거나 빠진 면 덮기를 쓰거나, 부품을 쓴 CAD 프로그램에서 고치세요.`);
      // the kernel's own refusal (its stitch leaves the body worse, a hole it cannot meet tangent): what the user can try
      return pair(`${subject[0]} is refused: the CAD kernel cannot repair the body${p.faces?.length ? ' (at ' + list(p.faces) + ')' : ''}. Try a smaller gap or Cover missing faces, or fix the part in the CAD program that wrote it.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 바디를 고치지 못합니다${p.faces?.length ? '(' + list(p.faces) + ')' : ''}. 틈을 줄이거나 빠진 면 덮기를 쓰거나, 부품을 쓴 CAD 프로그램에서 고치세요.`);
    }
    case 'CAD_DEFEATURE': {
      const subject = at ? [capital(at.en), at.ko] : ['Removing small features', '작은 형상 지우기'];
      if (p.reason === 'too_many')
        return pair(`${subject[0]} would remove ${p.count ?? 'more'} faces, more than the ${p.limit ?? ''} one removal may take. Use smaller sizes, or keep some of the groups found.`.replace(/ {2,}/g, ' '),
          `${subject[1]}을(를) 하면 면 ${p.count ?? '많은 수'}개를 지우게 되어, 한 번에 지울 수 있는 ${p.limit ?? ''}개를 넘습니다. 크기를 줄이거나 찾은 묶음 일부를 남기세요.`.replace(/ {2,}/g, ' '));
      // section 5.2: every group the kernel cannot remove, in `failed` (complete false: the search stopped at its time
      // limit); the user keeps them and applies again
      if (p.reason === 'kernel' && Array.isArray(p.failed) && p.failed.length) {
        const n = p.failed.length, names = p.failed.slice(0, 5).map(g => `${({hole: ['hole', '구멍'], fillet: ['fillet', '필렛'], chamfer: ['chamfer', '모따기']}[g.kind] ?? [String(g.kind), String(g.kind)])[0]} ${Number.isInteger(g.group) ? g.group + 1 : ''}`.trim());
        const namesKo = p.failed.slice(0, 5).map(g => `${({hole: '구멍', fillet: '필렛', chamfer: '모따기'})[g.kind] ?? String(g.kind)} ${Number.isInteger(g.group) ? g.group + 1 : ''}`.trim());
        const more = n > 5 ? [` and ${n - 5} more`, ` 외 ${n - 5}개`] : ['', ''];
        const partial = p.complete === false ? [' The search stopped at its time limit, so more groups may fail.', ' 검색이 시간 한도에서 멈춰 더 많은 묶음이 실패할 수 있습니다.'] : ['', ''];
        return pair(`${subject[0]} is refused: the CAD kernel cannot remove ${n} group${n === 1 ? '' : 's'} (${names.join(', ')}${more[0]}).${partial[0]} Keep ${n === 1 ? 'it' : 'these groups'} and apply again, or use smaller sizes.`,
          `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 묶음 ${n}개(${namesKo.join(', ')}${more[1]})를 지우지 못합니다.${partial[1]} 이 묶음을 남기고 다시 적용하거나 크기를 줄이세요.`);
      }
      if (p.reason === 'kernel') {
        const g = Number.isInteger(p.group) ? [` group ${p.group + 1}`, ` 묶음 ${p.group + 1}`] : [' a group', ' 묶음 하나'];
        return pair(`${subject[0]} is refused: the CAD kernel cannot close the gap left by${g[0]}${p.faces?.length ? ' (' + list(p.faces) + ')' : ''}. Keep that group, or use a smaller size.`,
          `${subject[1]}을(를) 할 수 없습니다: CAD 커널이${g[1]}${p.faces?.length ? '(' + list(p.faces) + ')' : ''}을(를) 지운 자리를 메우지 못합니다. 그 묶음을 남기거나 크기를 줄이세요.`);
      }
      if (p.reason === 'disconnected')
        return pair(`${subject[0]} would leave the body in ${p.pieces ?? 'several'} pieces. Keep the group that joins them, or use a smaller size.`,
          `${subject[1]}을(를) 하면 바디가 ${p.pieces ?? '여러'} 조각으로 나뉩니다. 조각을 잇는 묶음을 남기거나 크기를 줄이세요.`);
      return pair(`${subject[0]} gives a body that fails the validity check. Keep some of the groups found, or use smaller sizes.`,
        `${subject[1]}의 결과 바디가 유효성 검사를 통과하지 못합니다. 찾은 묶음 일부를 남기거나 크기를 줄이세요.`);
    }
    case 'CAD_ENCLOSURE': {
      const subject = at ? [capital(at.en), at.ko] : ['The enclosure', '둘러싼 영역'];
      // section 6.1: "all" means the bodies before the enclosure, so an enclosure first in the part has none
      if (p.reason === 'empty') return pair(`${subject[0]} has no body to be built around: choose an earlier body, or put the enclosure after one.`,
        `${subject[1]}에는 둘러쌀 바디가 없습니다: 앞선 바디를 고르거나 둘러싼 영역을 바디 뒤에 두세요.`);
      if (p.reason === 'invalid') return pair(`${subject[0]} gives a body that fails the validity check. Change its margin or shape.`, `${subject[1]}의 결과 바디가 유효성 검사를 통과하지 못합니다. 여백이나 모양을 바꾸세요.`);
      return pair(`${subject[0]} is refused: the CAD kernel cannot build it${p.bodies?.length ? ' around ' + list(p.bodies) : ''}. Change its margin or shape, or the bodies it encloses.`,
        `${subject[1]}을(를) 만들 수 없습니다: CAD 커널이 ${p.bodies?.length ? list(p.bodies) + ' 둘레에 ' : ''}이를 만들지 못합니다. 여백이나 모양, 둘러쌀 바디를 바꾸세요.`);
    }
    case 'CAD_CAVITY': {
      const subject = at ? [capital(at.en), at.ko] : ['The cavity', '빈 공간'];
      if (p.reason === 'none') return pair(`${subject[0]} is refused: ${p.from ?? 'the body'} has no inner void. A cavity is the space inside a hollow body.`,
        `${subject[1]}을(를) 만들 수 없습니다: ${p.from ?? '바디'}에 안쪽 빈 공간이 없습니다. 빈 공간은 속이 빈 바디의 안쪽입니다.`);
      if (p.reason === 'void') return pair(`${subject[0]} is refused: there is no void ${Number.isInteger(p.void) ? p.void + 1 : ''}; the body has ${p.count ?? 'fewer'} void${p.count === 1 ? '' : 's'}.`.replace(/ {2,}/g, ' '),
        `${subject[1]}을(를) 만들 수 없습니다: 빈 공간 ${Number.isInteger(p.void) ? p.void + 1 : ''}번이 없습니다. 바디의 빈 공간은 ${p.count ?? '그보다 적은'}개입니다.`.replace(/ {2,}/g, ' '));
      return pair(`${subject[0]} is refused: the CAD kernel cannot make a body of the void${p.faces?.length ? ' (at ' + list(p.faces) + ')' : ''}.`,
        `${subject[1]}을(를) 만들 수 없습니다: CAD 커널이 빈 공간으로 바디를 만들지 못합니다${p.faces?.length ? '(' + list(p.faces) + ')' : ''}.`);
    }
    case 'CAD_DRAFT': {
      const subject = at ? [capital(at.en), at.ko] : ['The draft', '구배'];
      const face = p.face ? [` ${p.face}`, ` ${p.face}`] : ['', ''];
      if (p.reason === 'pull')
        return pair(`Face${face[0]} cannot be drafted: it is not parallel to the pull direction (the normal of the neutral plane). A draft tilts side faces, not caps.`,
          `면${face[1]}에는 구배를 줄 수 없습니다: 당기는 방향(중립 평면의 법선)과 나란하지 않습니다. 구배는 끝면이 아니라 옆면을 기울입니다.`);
      if (p.reason === 'neutral')
        return pair(`Face${face[0]} cannot be drafted: it does not reach the neutral plane. Pick a neutral plane that crosses the face or touches its end.`,
          `면${face[1]}에는 구배를 줄 수 없습니다: 중립 평면에 닿지 않습니다. 면을 가로지르거나 면 끝에 닿는 중립 평면을 고르세요.`);
      if (p.reason === 'body')
        return pair(`Face${face[0]} is on another body than ${at ? at.en : 'the draft'}. Pick faces of its own body.`,
          `면${face[1]}이(가) ${at ? at.ko : '구배'}과(와) 다른 바디에 있습니다. 같은 바디의 면을 고르세요.`);
      if (p.reason === 'empty' || p.reason === 'disconnected')
        return pair(`${subject[0]} would leave ${p.reason === 'empty' ? 'no solid' : 'the body in separate pieces'}. Use a smaller angle or other faces.`,
          `${subject[1]}을(를) 하면 ${p.reason === 'empty' ? '입체가 남지 않습니다' : '바디가 여러 조각으로 나뉩니다'}. 각도를 줄이거나 다른 면을 고르세요.`);
      return pair(`${subject[0]} is refused: the CAD kernel cannot tilt the faces${p.face ? ' (at ' + p.face + ')' : ''}; at this angle drafted faces may meet each other. Use a smaller angle or fewer faces.`,
        `${subject[1]}을(를) 할 수 없습니다: CAD 커널이 면을 기울이지 못합니다${p.face ? '(' + p.face + ')' : ''}. 이 각도에서는 기울인 면끼리 만날 수 있습니다. 각도를 줄이거나 면을 줄이세요.`);
    }
    case 'CAD_EXPORT':
      // version 13 (cad_document_v13.md, coordination decision): no STEP export of an assembly in 7a
      if (p.reason === 'assembly')
        return pair('An assembly cannot be exported to STEP in this version. Export each part from a part document of its own; the mesh and results of the assembly export as usual.',
          '이 버전에서는 조립체를 STEP으로 내보낼 수 없습니다. 각 부품은 자기 부품 문서에서 내보내세요. 조립체의 메시와 결과는 보통처럼 내보낼 수 있습니다.', false);
      // version 12 (cad_document_v12.md section 10): a mesh or result export
      if (p.reason === 'name')
        return pair(`The mesh cannot be exported: the name ${JSON.stringify(String(p.name ?? ''))} is longer than 128 bytes or holds a double quote, a NUL or a line break, which the MSH format does not allow.`,
          `메시를 내보낼 수 없습니다: 이름 ${JSON.stringify(String(p.name ?? ''))}이(가) 128바이트보다 길거나 큰따옴표, NUL, 줄바꿈을 담고 있어 MSH 형식이 받지 않습니다.`, false);
      if (EXPORT_REASONS[p.reason])
        return pair(`This export cannot be written: ${EXPORT_REASONS[p.reason][0]}.`, `이 내보내기를 쓸 수 없습니다: ${EXPORT_REASONS[p.reason][1]}.`, false);
      // version 7: STEP
      if (p.reason === 'empty') return pair('The model has no body to export to STEP. Add a feature that makes a body first.',
        '모델에 STEP으로 내보낼 바디가 없습니다. 먼저 바디를 만드는 형상을 더하세요.', false);
      return pair(`The model cannot be exported to STEP: the STEP writer cannot write ${p.body ?? 'a body'}. The model is unchanged.`,
        `모델을 STEP으로 내보낼 수 없습니다: STEP 작성기가 ${p.body ?? '바디'}을(를) 쓰지 못합니다. 모델은 바뀌지 않았습니다.`, false);
    case 'CAD_WORKER':
      // no worker on the server (cad_replay.worker_missing): what to install, in worker_path()'s order
      if (p.reason === 'missing') return pair(`The CAD worker is not installed on this Studio server.${found[0]} ${WORKER_INSTALL[0]}`,
        `이 Studio 서버에 CAD 작업기가 설치되어 있지 않습니다.${found[1]} ${WORKER_INSTALL[1]}`, false);
      // version 16 section 30: the server ended the worker past its memory limit. Never the part's fault; asking again meets
      // the same limit, so it is not offered. A listing (kind 'list', set by the page) reads a file; every other request
      // works on the model. The limit is the server's setting OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB
      if (p.reason === 'memory') {
        const mb = Number.isFinite(p.limit_mb) ? [` ${Number(p.limit_mb).toLocaleString('en-US')} MB`, ` ${Number(p.limit_mb).toLocaleString('ko-KR')} MB`] : ['', ''];
        const raise = [' By default the limit is half of the computer\'s memory; the Studio server\'s setting OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB raises it.',
          ' 한도는 기본으로 컴퓨터 메모리의 절반이며, Studio 서버의 설정 OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB로 높일 수 있습니다.'];
        if (p.kind === 'list') return pair(`The CAD worker needed more than the${mb[0]} memory limit to read this file and was stopped. The model is unchanged. Use a file with fewer or simpler solids.${raise[0]}`,
          `이 파일을 읽는 데 CAD 작업기에 메모리 한도${mb[1]}보다 많은 메모리가 필요해 멈췄습니다. 모델은 그대로입니다. 솔리드가 더 적거나 단순한 파일을 쓰세요.${raise[1]}`, false);
        return pair(`The CAD worker needed more than the${mb[0]} memory limit and was stopped. The model is unchanged. Use fewer instances or a simpler part.${raise[0]}`,
          `CAD 작업기에 메모리 한도${mb[1]}보다 많은 메모리가 필요해 멈췄습니다. 모델은 그대로입니다. 인스턴스 수를 줄이거나 더 단순한 부품을 쓰세요.${raise[1]}`, false);
      }
      // version 16 sections 5 and 6: a feature the worker reads and does not build yet
      if (p.reason === 'not_implemented')
        return pair(`This CAD worker does not build ${p.op} features yet${where[0]}. Delete the ${p.op} feature to replay the rest of the model; the document keeps it otherwise.`,
          `이 CAD 작업기는 아직 ${p.op} 형상을 만들지 않습니다${where[1]}. 나머지 모델을 재생하려면 ${p.op} 형상을 지우세요. 지우지 않으면 문서에 그대로 남습니다.`);
      if (p.reason === 'history') return pair(`The feature is refused${where[0]}: ${REASONS.history[0]}.`, `형상을 만들 수 없습니다${where[1]}: ${REASONS.history[1]}.`);
      // a face the kernel's display mesh leaves undrawn (cad_document_v9.md section 8, display; a horn torus)
      if (p.reason === 'display') {
        const f = p.face ? ` face ${p.face}` : ' a face';
        return pair(`The model cannot be shown: the CAD kernel draws no part of${f}. A surface that meets its own axis, such as a torus whose tube touches the axis, can do this; for example, move the profile off the axis.`,
          `모델을 표시할 수 없습니다: CAD 커널이 ${p.face ? `면 ${p.face}` : '어느 면'}을(를) 전혀 그리지 못합니다. 자기 축에 닿는 곡면(관이 축에 닿는 토러스 등)에서 이런 일이 생깁니다. 예를 들어 프로파일을 축에서 떼어 놓으세요.`);
      }
      // stage 13: the worker's own stop while dividing the surfaces, with the shape worked out and kept for the next
      // request; asking again skips that part and so has more time, which may still not be enough
      if (p.reason === 'timeout' && p.during === 'sampling' && p.model_kept === true)
        return pair('The time ran out while the surfaces were being divided for meshing. The shape itself is done and kept, so trying again has more time for the surfaces. If it stops again, use a larger mesh size or curve tolerance. The model is unchanged.',
          '메시를 위해 곡면을 나누는 동안 시간이 다 되었습니다. 형상 자체는 완성되어 보관되었으므로, 다시 시도하면 곡면에 쓸 시간이 더 있습니다. 다시 멈추면 메시 크기나 곡선 허용오차를 키우세요. 모델은 바뀌지 않았습니다.', false);
      // the limits of version 7 section 10
      if (p.reason === 'timeout' && during === 'mesh' && enclosureIn(doc))
        return pair(`The CAD worker did not answer in time while preparing the faces for meshing (it may take 60 s plus 3 s per MiB of file text), so meshing was stopped. ${BLOCK_TIME(enclosureIn(doc))[0]} The model is unchanged.`,
          `CAD 작업기가 메시를 위해 면을 준비하는 동안 제때 답하지 않아(60 s에 파일 텍스트 MiB당 3 s까지) 메시 생성을 멈췄습니다. ${BLOCK_TIME(enclosureIn(doc))[1]} 모델은 바뀌지 않았습니다.`, false);
      if (p.reason === 'timeout' && during === 'mesh')
        return pair('The CAD worker did not answer in time while preparing the faces for meshing (it may take 60 s plus 3 s per MiB of file text), so meshing was stopped. The model has too many or too complex faces to prepare in that time; a larger mesh size does not always help. Export a simpler version of the part from its CAD program (fewer faces). The model is unchanged.',
          'CAD 작업기가 메시를 위해 면을 준비하는 동안 제때 답하지 않아(60 s에 파일 텍스트 MiB당 3 s까지) 메시 생성을 멈췄습니다. 그 시간 안에 준비하기에는 면이 너무 많거나 복잡합니다. 메시 크기를 키워도 늘 도움이 되지는 않습니다. 원래 CAD 프로그램에서 면이 더 적은 단순한 부품으로 내보내세요. 모델은 바뀌지 않았습니다.', false);
      // stage 8 (workspace-cad-task.mjs): the limit the request reached and what it was doing, when the page knows them
      if (p.reason === 'timeout' && Number.isFinite(p.limit_s)) {
        const s = p.limit_s;
        if (p.kind === 'list') return pair(`Reading the file took longer than the CAD worker's limit for it (${s} s: 60 s plus 3 s per MiB of file text), so it was stopped. Export a simpler version of the part from its CAD program (fewer faces), or export its solids to separate files and import them one at a time. Nothing was imported.`,
          `파일 읽기가 CAD 작업기의 한도(${s} s: 60 s에 파일 텍스트 MiB당 3 s)를 넘어 멈췄습니다. 원래 CAD 프로그램에서 면이 더 적은 단순한 부품으로 내보내거나, 솔리드를 파일 여러 개로 나눠 내보낸 뒤 하나씩 가져오세요. 아무것도 가져오지 않았습니다.`, false);
        if (p.kind === 'export') return pair(`Writing the STEP file took longer than the CAD worker's limit for this model (${s} s: 60 s plus 3 s per MiB of file text), so it was stopped. No file was written; the model is unchanged.`,
          `STEP 파일 쓰기가 이 모델에 대한 CAD 작업기의 한도(${s} s: 60 s에 파일 텍스트 MiB당 3 s)를 넘어 멈췄습니다. 파일을 쓰지 않았고 모델은 바뀌지 않았습니다.`, false);
        // the walk of batch 13: with an enclosure, cutting the parts out of the block is what takes the time, not the file
        const block = enclosureIn(doc);
        if (p.kind === 'replay' && block) return pair(`The CAD worker did not finish rebuilding the model within its limit for this model (${s} s: 60 s plus 3 s per MiB of file text), so the request was stopped. ${BLOCK_TIME(block)[0]} The model is unchanged.`,
          `CAD 작업기가 이 모델에 대한 한도(${s} s: 60 s에 파일 텍스트 MiB당 3 s) 안에 모델을 다시 만들지 못해 요청을 멈췄습니다. ${BLOCK_TIME(block)[1]} 모델은 바뀌지 않았습니다.`, false);
        if (p.kind === 'replay') return pair(`The CAD worker did not finish rebuilding the model within its limit for this model (${s} s: 60 s plus 3 s per MiB of file text), so the request was stopped. A large imported file or a dense solid takes long: import a simpler version of the part (fewer faces), or its solids from separate files. The model is unchanged.`,
          `CAD 작업기가 이 모델에 대한 한도(${s} s: 60 s에 파일 텍스트 MiB당 3 s) 안에 모델을 다시 만들지 못해 요청을 멈췄습니다. 큰 가져온 파일이나 촘촘한 솔리드는 오래 걸립니다. 면이 더 적은 단순한 부품을 가져오거나, 솔리드를 파일 여러 개로 나눠 가져오세요. 모델은 바뀌지 않았습니다.`, false);
      }
      // stage 8: the request's worker ended by its Stop (cad_replay.cancel); the page words its own CAD_CANCELLED
      if (p.reason === 'cancelled') return pair('The CAD request was stopped, and the CAD worker serving it was ended. The model is unchanged.',
        'CAD 요청을 멈추고 그 요청의 CAD 작업기를 끝냈습니다. 모델은 바뀌지 않았습니다.', false);
      if (p.reason === 'timeout') return pair('The CAD worker did not answer in time (it may take 60 s plus 3 s per MiB of file text), so the request was stopped. A large STEP file or a dense solid can take long; try a smaller file or fewer solids. The model is unchanged.',
        'CAD 작업기가 제때 답하지 않아(60 s에 파일 텍스트 MiB당 3 s까지) 요청을 멈췄습니다. 큰 STEP 파일이나 촘촘한 솔리드는 오래 걸릴 수 있습니다. 더 작은 파일이나 더 적은 솔리드로 해 보세요. 모델은 바뀌지 않았습니다.', false);
      // the worker ended without an answer: a fault of the program, whatever the file holds
      if (p.reason === 'stopped') return pair('The CAD worker stopped unexpectedly before it could answer. This is a fault in the program, which this model or file brought out. Please report it, with the file if you can share it. The model is unchanged.',
        'CAD 작업기가 답하기 전에 예기치 않게 멈췄습니다. 이 모델이나 파일 때문에 드러난 프로그램의 결함입니다. 이 문제를 알려 주시고, 보낼 수 있으면 파일도 함께 보내 주세요. 모델은 바뀌지 않았습니다.', false);
      return pair('The CAD worker could not build the model.', 'CAD 작업기가 모델을 만들지 못했습니다.');
    // stage 8 (workspace-cad-task.mjs): the user stopped the request. The page changed nothing. params.stopped: the
    // server ended the worker; otherwise it may still be busy with the request until it ends or reaches its limit
    case 'CAD_CANCELLED': {
      const after = Number.isFinite(p.elapsed_s) ? [` after ${p.elapsed_s} s`, `(${p.elapsed_s} s 뒤)`] : ['', ''];
      const done = p.kind === 'list' ? ['Nothing was imported.', '아무것도 가져오지 않았습니다.'] : p.kind === 'export' ? ['No file was written; the model is unchanged.', '파일을 쓰지 않았고 모델은 바뀌지 않았습니다.'] : ['The model is unchanged.', '모델은 바뀌지 않았습니다.'];
      const busy = Number.isFinite(p.limit_s) ? [` The CAD worker may still finish this work in the background, for at most ${p.limit_s} s from when it started; until then a new CAD request may be refused as busy.`,
        ` CAD 작업기는 이 일을 뒤에서 마저 할 수 있으며, 시작부터 최대 ${p.limit_s} s까지입니다. 그동안 새 CAD 요청은 작업기가 사용 중이라며 거부될 수 있습니다.`] : ['', ''];
      if (p.stopped === true) return pair(`Stopped the CAD worker${after[0]}. ${done[0]}`, `CAD 작업기를 멈췄습니다${after[1]}. ${done[1]}`, false);
      return pair(`Stopped waiting for the CAD worker${after[0]}. ${done[0]}${busy[0]}`, `CAD 작업기 기다리기를 멈췄습니다${after[1]}. ${done[1]}${busy[1]}`, false);
    }
    case 'CAD_BUSY':
      return pair('The CAD worker is busy with other requests; a request stopped on this page may still be finishing in the background. Try again in a moment. The model is unchanged.',
        'CAD 작업기가 다른 요청을 처리하고 있습니다. 이 페이지에서 멈춘 요청이 뒤에서 아직 끝나는 중일 수 있습니다. 잠시 뒤 다시 시도하세요. 모델은 바뀌지 않았습니다.', false);
    case 'CAD_MESH_UNSUPPORTED': {
      // version 16 section 11: a condition on a face the volume mesh gives no triangle (after meshing, before the
      // solve); the mesh exists, so the words are the condition's, not the mesh's
      if (p.reason === 'no_triangle')
        return pair(`Face ${p.face ?? '?'} of condition ${p.condition ?? '?'} gets no triangle in the volume mesh, so the condition would act on nothing. Take the face out of the condition, or mesh with a smaller size.`,
          `조건 ${p.condition ?? '?'}의 면 ${p.face ?? '?'}이(가) 볼륨 메시에서 삼각형을 하나도 받지 못해, 그 조건은 아무것에도 작용하지 않습니다. 그 면을 조건에서 빼거나, 더 작은 크기로 메시를 만드세요.`, false);
      // version 16 section 21.1: the surface triangles of all bodies passed the worker's sampling limit; the count is where
      // the sampling stopped, so a lower bound, and no face is to blame
      if (p.reason === 'triangles') {
        const n = x => Number(x).toLocaleString('en-US', {maximumFractionDigits: 0}), nk = x => Number(x).toLocaleString('ko-KR', {maximumFractionDigits: 0});
        const has = Number.isFinite(p.triangles) && Number.isFinite(p.limit);
        // version 16 section 23: refused before any sampling, from the areas and edges of the faces of mesh_size
        // conditions too small for them; N is the least those faces need, and only those conditions' sizes lower it
        const named = Array.isArray(p.conditions) ? p.conditions.filter(c => typeof c === 'string' && c) : [];
        if (named.length) {
          const one = named.length === 1, list = named.join(', ');
          return pair(`Mesh size condition${one ? '' : 's'} ${list} ${one ? 'is' : 'are'} too small for ${one ? 'its' : 'their'} curved faces: they would need at least ${has ? `${n(p.triangles)} triangles, over the CAD worker's limit of ${n(p.limit)}` : 'more triangles than the CAD worker samples'}. Make ${one ? "that condition's size" : "those conditions' sizes"} larger; the run's mesh size and curve tolerance do not change it. The model itself is valid; you can keep editing and saving it.`,
            `메시 크기 조건 ${list}이(가) 곡면에 비해 너무 작습니다: 그 면에 삼각형이 ${has ? `적어도 ${nk(p.triangles)}개 필요해 CAD 작업기의 한도 ${nk(p.limit)}개를 넘습니다` : 'CAD 작업기가 나누는 것보다 많이 필요합니다'}. ${one ? '그 조건의' : '그 조건들의'} 크기를 키우세요. 실행의 메시 크기와 곡선 허용오차로는 바뀌지 않습니다. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.`, false);
        }
        return pair(`The model's surfaces need more triangles than the CAD worker samples${has ? `: at least ${n(p.triangles)} at this size, over its limit of ${n(p.limit)} (the sampling stops once it passes the limit)` : ''}. Use a larger size or a larger curve tolerance. The model itself is valid; you can keep editing and saving it.`,
          `모델의 표면에 CAD 작업기가 나누는 것보다 많은 삼각형이 필요합니다${has ? `: 이 크기에서 적어도 ${nk(p.triangles)}개로 한도 ${nk(p.limit)}개를 넘습니다(한도를 넘으면 더 나누지 않습니다)` : ''}. 크기나 곡선 허용오차를 키우세요. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.`, false);
      }
      if (V6_MESH_REASONS[p.reason]) {
        const [en, ko] = V6_MESH_REASONS[p.reason](p, {doc, h_mm});
        return pair(`This model cannot be meshed: ${en}. The model itself is valid; you can keep editing and saving it.`,
          `이 모델의 메시를 만들 수 없습니다: ${ko}. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.`, false);
      }
      const [en, ko] = reason(MESH_REASONS, p.reason);
      return pair(`This model is not meshed in this version: ${en}. The model itself is valid; you can keep editing and saving it.`,
        `이 버전에서는 이 모델의 메시를 만들 수 없습니다: ${ko}. 모델 자체는 유효하므로 계속 편집하고 저장할 수 있습니다.`, false);
    }
    case 'CAD_MESH_QUALITY': {
      if (p.reason === 'mesher') {
        const target = {en: p.body ?? 'the model', ko: p.body ?? '이 모델'};
        if (MESHER_DEFECTS.has(p.stage) || !MESHER_STAGES[p.stage])
          return pair(`${target.en} could not be meshed because of an internal error (${p.stage ?? 'internal'}). Please report it; the model is unchanged.`.replace(/^t/, 'T'),
            `내부 오류(${p.stage ?? 'internal'})로 ${target.ko}의 메시를 만들지 못했습니다. 이 문제를 알려 주세요. 모델은 바뀌지 않았습니다.`, false);
        const [se, sk] = MESHER_STAGES[p.stage];
        return pair(`The mesher could not build ${p.body ?? 'the volume mesh'} (${se} step). Try a different mesh size or curve tolerance; the model is unchanged.`,
          `메시 생성기가 ${p.body ? p.body + '의 메시를' : '체적 메시를'} 만들지 못했습니다(${sk} 단계). 메시 크기나 곡선 허용오차를 바꿔 보세요. 모델은 바뀌지 않았습니다.`, false);
      }
      if (p.reason === 'sliver') {
        // min_ratio: the smallest V / h_loc³ over the tetrahedra (h_loc the size field at its centroid)
        // rounding can make it 0 or slightly negative even for an accepted tetrahedron: say "about 0"
        const r = p.min_ratio, v = Number.isFinite(r) ? (r > 0 ? r.toExponential(1).replace('e+', 'e') : null) : undefined;
        const [ve, vk] = v === undefined ? ['', ''] : v === null ? [' (smallest relative volume about 0)', '(가장 작은 상대 부피 약 0)']
          : [` (smallest relative volume ${v})`, `(가장 작은 상대 부피 ${v})`];
        const smaller = smallerSizeText(p) ?? ['', ''];
        return pair(`The volume mesh${p.body ? ' of ' + p.body : ''} has nearly flat tetrahedra${ve}, so its solution cannot be trusted. ${RETRY[0]}${smaller[0]}`,
          `${p.body ? p.body + '의 ' : ''}체적 메시에 거의 납작한 사면체가 있어${vk} 해석을 믿을 수 없습니다. ${RETRY[1]}${smaller[1]}`, false);
      }
      if (p.reason === 'angle') {
        const a = Number.isFinite(p.min_angle_deg) ? fmt(p.min_angle_deg) : null;
        return pair(`The surface mesh of face ${p.face ?? ''} has a triangle with an angle of ${a ?? 'less than 15'} degrees${a ? ', below 15' : ''}, so its solution cannot be trusted. ${RETRY[0]}`.replace(/ {2,}/g, ' '),
          `면 ${p.face ?? ''}의 표면 메시에 각이 ${a ? a + '도로 15도보다 작은' : '15도보다 작은'} 삼각형이 있어 해석을 믿을 수 없습니다. ${RETRY[1]}`.replace(/ {2,}/g, ' '), false);
      }
      const [en, ko] = reason(QUALITY_REASONS, p.reason);
      const what = [p.body, p.face].filter(Boolean).join(', ');
      return pair(`The mesh failed its checks${what ? ' (' + what + ')' : ''}: ${en}. Try a smaller size; the model is unchanged.`,
        `메시가 검사를 통과하지 못했습니다${what ? '(' + what + ')' : ''}: ${ko}. 크기를 줄여 보세요. 모델은 바뀌지 않았습니다.`, false);
    }
    case 'CAD_MESH_TIMEOUT': {
      // version 16 section 21.5: the server's sentence (the message table's Korean), with a smaller size where it says so;
      // without the keys the message is worded from the table as before
      const smaller = smallerSizeText(p);
      if (!smaller) return null;
      return pair(`CAD volume meshing timed out.${smaller[0]}`, `CAD 체적 메시 생성이 제한 시간을 넘었습니다.${smaller[1]}`, false);
    }
    case 'CAD_MESH_LIMIT': {
      // version 9: {reason elements | time, estimate, limit}; older replies carry no numbers
      const n = x => Number(x).toLocaleString('en-US', {maximumFractionDigits: 0}), nk = x => Number(x).toLocaleString('ko-KR', {maximumFractionDigits: 0});
      const has = Number.isFinite(p.estimate) && Number.isFinite(p.limit);
      // stage 8: when small features, not the target size, set the mesh (the estimate's tetrahedra at least
      // FEATURE_BOUND times what the target sizes alone give), a larger size changes little: say so and point to
      // clean-up; without the two counts, or below that ratio, the sentence is as before
      // version 16 section 21: where the reply gives the curved surfaces' share and it is under TOLERANCE_SHARE, thin
      // walls set the count, which a larger size does lower (a flat plate), so that sentence is not said
      const {held, tolerance} = countHint(p);
      const clean = [' Or remove small features (Clean-up and regions › Remove small features).', ' 아니면 작은 형상을 지우세요(정리와 영역 › 작은 형상 지우기).'];
      // version 16 section 24: a mesh, made or kept, over the limit of a run with a structure; it stays kept for heat
      // and electric runs, which take more
      if (p.reason === 'structure_elements') {
        const t = Number.isFinite(p.tetrahedra) && Number.isFinite(p.limit);
        return pair(`The mesh has ${t ? `${n(p.tetrahedra)} tetrahedra, more than the ${n(p.limit)}` : 'more tetrahedra than'} a run with a structure takes. Use a larger mesh size for this study. The mesh is kept: heat and electric runs at these settings can still use it.`,
          `메시의 사면체가 ${t ? `${nk(p.tetrahedra)}개로, 구조가 든 실행이 받는 ${nk(p.limit)}개를 넘습니다` : '구조가 든 실행이 받는 수를 넘습니다'}. 이 스터디에는 메시 크기를 키우세요. 메시는 보관되므로 같은 설정의 열·전기 실행은 그대로 쓸 수 있습니다.`, false);
      }
      // version 16 section 15.6: at element_order 2, the estimated displacement unknowns before meshing
      if (p.reason === 'unknowns')
        return held
          ? pair(`Second-order elements would need about ${has ? `${n(p.estimate)} unknowns, more than the ${n(p.limit)} the solver takes` : 'more unknowns than the solver takes'}.${held[0]} ${studyKind === 'buckling' ? 'Remove small features (Clean-up and regions › Remove small features).' : 'Remove small features (Clean-up and regions › Remove small features) or use element order 1.'}`,
            `2차 요소로는 미지수가 ${has ? `약 ${nk(p.estimate)}개로, 풀이기가 받는 ${nk(p.limit)}개를 넘습니다` : '풀이기가 받는 수를 넘습니다'}.${held[1]} ${studyKind === 'buckling' ? '작은 형상을 지우세요(정리와 영역 › 작은 형상 지우기).' : '작은 형상을 지우거나(정리와 영역 › 작은 형상 지우기) 요소 차수를 1로 하세요.'}`, false)
          : pair(`Second-order elements would need about ${has ? `${n(p.estimate)} unknowns, more than the ${n(p.limit)} the solver takes` : 'more unknowns than the solver takes'}. ${studyKind === 'buckling' ? 'Use a larger mesh size: a buckling study is solved at second order only.' : 'Use a larger mesh size or element order 1.'}`,
            `2차 요소로는 미지수가 ${has ? `약 ${nk(p.estimate)}개로, 풀이기가 받는 ${nk(p.limit)}개를 넘습니다` : '풀이기가 받는 수를 넘습니다'}. ${studyKind === 'buckling' ? '메시 크기를 키우세요. 좌굴 스터디는 2차로만 풉니다.' : '메시 크기를 키우거나 요소 차수를 1로 하세요.'}`, false);
      // version 12: the calibrated memory estimate, in MB
      // version 16 section 21.4: the memory refusal carries the count's keys, worded by the same rule
      if (p.reason === 'memory') {
        const lead = [`Solving this model would need more memory than the server allows for one run${has ? ` (about ${n(p.estimate)} MB, limit ${n(p.limit)} MB)` : ''}.`,
          `이 모델을 풀려면 서버가 실행 하나에 허용하는 것보다 많은 메모리가 필요합니다${has ? `(약 ${nk(p.estimate)} MB, 한도 ${nk(p.limit)} MB)` : ''}.`];
        if (held && tolerance) return pair(`${lead[0]}${held[0]}${tolerance[0]}${clean[0]}${SOLVE_LIMIT[0]}`, `${lead[1]}${held[1]}${tolerance[1]}${clean[1]}${SOLVE_LIMIT[1]}`, false);
        if (held) return pair(`${lead[0]}${held[0]} Remove small features (Clean-up and regions › Remove small features).${SOLVE_LIMIT[0]}`, `${lead[1]}${held[1]} 작은 형상을 지우세요(정리와 영역 › 작은 형상 지우기).${SOLVE_LIMIT[1]}`, false);
        return pair(`${lead[0]} Use a larger size, or larger body and face mesh sizes.${SOLVE_LIMIT[0]}`, `${lead[1]} 크기나 바디·면의 메시 크기를 키우세요.${SOLVE_LIMIT[1]}`, false);
      }
      // version 9 section 7 (counts settled in stage 6c): estimate F, the curved faces times their
      // pattern applications, against the limit 400; not seconds, and not the mesh size's to change
      if (p.reason === 'time')
        return pair(`Meshing this model would take too long${has ? `: it has about ${n(p.estimate)} curved faces to sample after its patterns, more than the ${n(p.limit)} a mesh may take` : ''}. Use fewer pattern copies or holes.`,
          `이 모델의 메시를 만드는 데 너무 오래 걸립니다${has ? `. 패턴을 적용한 뒤 나눌 곡면이 약 ${nk(p.estimate)}개로, 메시가 받을 수 있는 ${nk(p.limit)}개를 넘습니다` : ''}. 패턴 복사본이나 구멍 수를 줄이세요.`, false);
      // version 16 section 21: a count that stopped once it passed the limit is a lower bound ("at least"); where the
      // curved surfaces set the count (bound, at or above TOLERANCE_SHARE) and the reply names the curve tolerance, a
      // larger one helps (twice the present one, as
      // measured on three parts, is an example, not a promise), at the cost of fewer pieces round small fillets
      // version 16 section 21.4: the mesher's own cap, after a count within the limit
      const count = !has ? ['', '']
        : p.after_meshing === true
          ? [` (limit ${n(p.limit)} tetrahedra; about ${n(p.estimate)} were counted before meshing)`,
            `(한도 ${nk(p.limit)}개. 메시 전에는 사면체를 약 ${nk(p.estimate)}개로 셌습니다)`]
        : p.whole === false
          ? [` (at least ${n(p.estimate)} tetrahedra counted, limit ${n(p.limit)}; the count stops once it passes the limit)`,
            `(사면체를 적어도 ${nk(p.estimate)}개로 셈, 한도 ${nk(p.limit)}개; 한도를 넘으면 더 세지 않습니다)`]
        : Number.isFinite(p.estimate_limit) && p.estimate_limit > p.limit
          // version 16 section 24: a heat or electric run is meshed past its limit, to see, up to estimate_limit
          ? [` (about ${n(p.estimate)} tetrahedra counted, over the ${n(p.estimate_limit)} a count may reach before meshing; the mesh itself may have ${n(p.limit)})`,
            `(사면체를 약 ${nk(p.estimate)}개로 세어 메시 전에 셈이 닿을 수 있는 ${nk(p.estimate_limit)}개를 넘습니다. 메시 자체의 한도는 ${nk(p.limit)}개)`]
          : [` (about ${n(p.estimate)} tetrahedra, limit ${n(p.limit)})`, `(사면체 약 ${nk(p.estimate)}개, 한도 ${nk(p.limit)}개)`];
      const exceed = p.after_meshing === true ? ['The mesh exceeded the element limit', '메시가 요소 한도를 넘었습니다'] : ['The mesh would exceed the element limit', '메시가 요소 한도를 넘습니다'];
      if (held && tolerance)
        return pair(`${exceed[0]}${count[0]}.${held[0]}${tolerance[0]}${clean[0]}`,
          `${exceed[1]}${count[1]}.${held[1]}${tolerance[1]}${clean[1]}`, false);
      if (held)
        return pair(`${exceed[0]}${count[0]}.${held[0]} Remove small features (Clean-up and regions › Remove small features).`,
          `${exceed[1]}${count[1]}.${held[1]} 작은 형상을 지우세요(정리와 영역 › 작은 형상 지우기).`, false);
      return pair(`${exceed[0]}${count[0]}. Use a larger size, or larger body and face mesh sizes.`,
        `${exceed[1]}${count[1]}. 크기나 바디·면의 메시 크기를 키우세요.`, false);
    }
    case 'CAD_MATERIAL_MISSING':
      return pair(`${p.body ?? 'A body'} has no material. Choose one under Bodies before solving.`,
        `${p.body ?? '바디'}에 재료가 없습니다. 해석하기 전에 바디에서 재료를 고르세요.`, false);
    case 'CAD_MATERIAL_PROPERTY': {
      // version 14 (section 9): the capacity at constant strain of a coupled thermo-elastic run is not positive
      if (p.reason === 'capacity') {
        const m = materialName(doc, p.material), c = Number.isFinite(p.capacity_j_m3_k) ? ` (${fmt(p.capacity_j_m3_k)} J/(m³·K)${Number.isFinite(p.kelvin) ? ` at ${fmt(p.kelvin)} K` : ''})` : '';
        const ck = Number.isFinite(p.capacity_j_m3_k) ? `(${Number.isFinite(p.kelvin) ? `${fmt(p.kelvin)} K에서 ` : ''}${fmt(p.capacity_j_m3_k)} J/(m³·K))` : '';
        return pair(`The coupled thermo-elastic heat cannot be solved in ${p.body ?? 'a body'}: with its material ${p.material ?? ''}${m[0]}, the heat capacity at constant strain, ρc − 3 T₀ α β, is not positive${c}. Check its density, specific heat, Young's modulus, thermal expansion and Poisson's ratio, or turn the thermoelastic heat off.`.replace(/ {2,}/g, ' '),
          `${p.body ?? '바디'}에서 열탄성 연성 열을 풀 수 없습니다: 재료 ${p.material ?? ''}${m[1]}로는 변형률 일정 열용량 ρc − 3 T₀ α β가 양수가 아닙니다${ck}. 밀도, 비열, 영률, 열팽창 계수, 푸아송 비를 확인하거나 열탄성 발열을 끄세요.`.replace(/ {2,}/g, ' '), false);
      }
      // version 16 section 19.2: a study with an acceleration weighs every body it solves; `bodies` names all that lack a density
      if (p.property === 'density' && Array.isArray(p.bodies) && p.bodies.length) {
        const who = p.bodies.join(', '), mats = [...new Set(p.bodies.map(b => (doc?.bodies ?? []).find(x => x.body === b)?.material).filter(Boolean))];
        const names = mats.map(id => { const n = (doc?.materials ?? []).find(x => x.id === id)?.name; return n ? `${id} (${n})` : id; }).join(', ');
        return pair(`This study has a gravity or acceleration, so it weighs every body it solves, and ${who} ${p.bodies.length === 1 ? 'has' : 'have'} no density${names ? ` (material ${names})` : ''}. Enter the density under Materials, or leave the body out under Bodies solved.`,
          `이 스터디에는 중력이나 가속도가 있어 푸는 모든 바디의 무게를 재는데, ${who}에 밀도가 없습니다${names ? `(재료 ${names})` : ''}. 재료에서 밀도를 입력하거나, 푸는 바디에서 그 바디를 빼세요.`, false);
      }
      const [pe, pk] = PROPERTIES[p.property] ?? [String(p.property ?? 'a property'), String(p.property ?? '속성')];
      const m = (doc?.materials ?? []).find(x => x.id === p.material), name = m?.name ? ` (${m.name})` : '', kname = m?.name ? `(${m.name})` : '';
      return pair(`This study needs the ${pe} of ${p.body ?? 'a body'}, and its material ${p.material ?? ''}${name} has none. Enter it under Materials.`.replace(/ {2,}/g, ' '),
        `이 스터디에는 ${p.body ?? '바디'}의 ${pk}${subject(pk)} 필요한데, 그 재료 ${p.material ?? ''}${kname}에 값이 없습니다. 재료에서 입력하세요.`.replace(/ {2,}/g, ' '), false);
    }
    // version 14 (cad_document_v14.md sections 4, 9 and 11)
    case 'CAD_MATERIAL_RANGE': {
      const m = materialName(doc, p.material), [pe, pk] = PROPERTIES[p.property] ?? [String(p.property ?? 'a property'), String(p.property ?? '속성')];
      if (p.reason === 'no_temperature') {
        const st = (doc?.studies ?? []).find(x => x.id === p.study), sn = st?.name ? [` (${st.name})`, `(${st.name})`] : ['', ''];
        // version 17 section 17.3: a buckling study reads no temperature, so the advice is one number, not another kind
        if (st?.kind === 'buckling')
          return pair(`The ${pe} of material ${p.material ?? ''}${m[0]} is a table against temperature, and buckling study ${p.study ?? ''}${sn[0]} takes no temperature to read it at. Give the property as one number for this study.`.replace(/ {2,}/g, ' '),
            `재료 ${p.material ?? ''}${m[1]}의 ${pk}${subject(pk)} 온도에 대한 표인데, 좌굴 스터디 ${p.study ?? ''}${sn[1]}는 표를 읽을 온도를 쓰지 않습니다. 이 스터디에서는 속성을 수 하나로 주세요.`.replace(/ {2,}/g, ' '), false);
        return pair(`The ${pe} of material ${p.material ?? ''}${m[0]} is a table against temperature, and study ${p.study ?? ''}${sn[0]} solves no temperature to read it at. Run it in a ${p.property === 'electrical_conductivity' ? 'Joule' : 'thermo-structural'} study, or give the property as a number.`.replace(/ {2,}/g, ' '),
          `재료 ${p.material ?? ''}${m[1]}의 ${pk}${subject(pk)} 온도에 대한 표인데, 스터디 ${p.study ?? ''}${sn[1]}는 표를 읽을 온도를 풀지 않습니다. ${p.property === 'electrical_conductivity' ? '줄 발열' : '열-구조'} 스터디에서 실행하거나 속성을 수로 주세요.`.replace(/ {2,}/g, ' '), false);
      }
      const r = Array.isArray(p.range) && p.range.length === 2 && p.range.every(Number.isFinite) ? p.range : null;
      const range = r ? [`, outside its table from ${fmt(r[0])} to ${fmt(r[1])} K`, `. 표의 범위 ${fmt(r[0])}~${fmt(r[1])} K를 벗어납니다`] : ['', ''];
      const t = Number.isFinite(p.kelvin) ? fmt(p.kelvin) + ' K' : null;
      if (!p.body) // the study's reference temperature outside the thermal expansion table
        return pair(`The reference temperature${t ? ` ${t}` : ''} of the thermo-structural study lies outside the ${pe} table of material ${p.material ?? ''}${m[0]}${range[0]}. Extend the table to it, or change the reference temperature.`.replace(/ {2,}/g, ' '),
          `열-구조 스터디의 기준 온도${t ? ` ${t}` : ''}가 재료 ${p.material ?? ''}${m[1]}의 ${pk} 표 밖에 있습니다${range[1]}. 표를 그 온도까지 늘리거나 기준 온도를 바꾸세요.`.replace(/ {2,}/g, ' '), false);
      return pair(`The solve reached ${t ?? 'a temperature'} in ${p.body}${range[0]}: the ${pe} of material ${p.material ?? ''}${m[0]} is not extrapolated. Extend the table to cover it (a last point with the same value holds it constant), or change the loads. Nothing was saved.`.replace(/ {2,}/g, ' '),
        `해석이 ${p.body}에서 ${t ?? '어떤 온도'}에 이르렀습니다${range[1]}. 재료 ${p.material ?? ''}${m[1]}의 ${pk}${subject(pk)} 외삽하지 않습니다. 표를 그 온도까지 늘리거나(같은 값의 마지막 점을 두면 일정하게 유지됩니다) 하중을 바꾸세요. 아무것도 저장하지 않았습니다.`.replace(/ {2,}/g, ' '), false);
    }
    // version 15 (cad_document_v15.md section 9.4): a field could not be moved between two meshes of a run
    case 'CAD_TRANSFER': {
      const [fe, fk] = MESH_PARTS[p.from] ?? [String(p.from ?? 'one'), String(p.from ?? '한')], [te, tk] = MESH_PARTS[p.to] ?? [String(p.to ?? 'another'), String(p.to ?? '다른')];
      if (p.reason === 'bodies') {
        const b = Array.isArray(p.bodies) && p.bodies.length ? ` (${list(p.bodies)})` : '';
        return pair(`The ${fe} mesh and the ${te} mesh of this run do not hold the same bodies${b}, so no field can move between them. Nothing was saved.`,
          `이 실행의 ${fk} 메시와 ${tk} 메시가 같은 몸체를 담고 있지 않아${b.trim()} 둘 사이에 장을 옮길 수 없습니다. 아무것도 저장하지 않았습니다.`, false);
      }
      const [we, wk] = TRANSFER_FIELDS[`${p.from}>${p.to}`] ?? ['field', '장'];
      const num = x => Number.isFinite(x) ? String(Number(Number(x).toPrecision(3))) : '?';
      const at = Array.isArray(p.node_mm) && p.node_mm.length === 3 ? ` at (${p.node_mm.map(num).join(', ')}) mm` : '';
      const atk = Array.isArray(p.node_mm) && p.node_mm.length === 3 ? `((${p.node_mm.map(num).join(', ')}) mm)` : '';
      const dist = Number.isFinite(p.distance_mm) ? ` ${num(p.distance_mm)} mm` : '', lim = Number.isFinite(p.limit_mm) ? ` of ${num(p.limit_mm)} mm` : '', limk = Number.isFinite(p.limit_mm) ? ` ${num(p.limit_mm)} mm` : '';
      const body = p.body ? ` of ${p.body}` : '', bodyk = p.body ? `${p.body}의 ` : '';
      return pair(`Moving the ${we} from the ${fe} mesh to the ${te} mesh failed: a node${body}${at} lies${dist} outside the ${fe} mesh, beyond the limit${lim}. Give both parts the same mesh settings, or a finer curve tolerance on the coarser one. Nothing was saved.`,
        `${fk} 메시에서 ${tk} 메시로 ${wk}${wk.endsWith('도') ? '를' : '을'} 옮기지 못했습니다. ${bodyk}절점${atk}이 ${fk} 메시 밖으로${dist} 떨어져 한도${limk}를 넘습니다. 두 부분에 같은 메시 설정을 주거나, 더 성긴 쪽의 곡선 허용 오차를 줄이세요. 아무것도 저장하지 않았습니다.`, false);
    }
    // version 16 section 15.3: a study at element_order 2 that this version solves at first order only; one reason,
    // the first that applies (heat_study, tables, meshes)
    case 'CAD_ELEMENT_ORDER': {
      const sid = (path ?? '').match(/^\/studies\/(\d+)/)?.[1], st = sid === undefined ? null : doc?.studies?.[Number(sid)];
      const who = st ? [`Study ${st.id}${st.name ? ` (${st.name})` : ''}`, `스터디 ${st.id}${st.name ? `(${st.name})` : ''}`] : ['The study', '스터디'];
      const first = ['Set its element order to first order, or ', '요소 차수를 1차로 바꾸거나 '];
      if (p.reason === 'heat_study') {
        if (p.study) {
          const h = (doc?.studies ?? []).find(x => x.id === p.study), hn = h?.name ? [` (${h.name})`, `(${h.name})`] : ['', ''];
          return pair(`${who[0]} cannot be solved at second order: its temperature comes from study ${p.study}${hn[0]}, which is solved at first order, and the transient thermo-elasticity takes first order only. ${first[0]}take the temperature from the study's own steady heat (Temperature from: Steady heat of the thermal conditions).`,
            `${who[1]}: 2차로 풀 수 없습니다. 온도를 스터디 ${p.study}${hn[1]}에서 받는데, 그 스터디는 1차로 풀며 과도 열탄성은 1차만 받습니다. ${first[1]}온도 출처를 이 스터디의 정상 열(열 조건의 정상 열)로 바꾸세요.`, false);
        }
        return pair(`${who[0]} cannot be solved at second order: its thermoelastic heat needs a transient heat study, which is solved at first order. ${first[0]}clear Thermoelastic heat.`,
          `${who[1]}: 2차로 풀 수 없습니다. 열탄성 발열에는 과도 열 스터디가 필요한데, 그 스터디는 1차로 풉니다. ${first[1]}열탄성 발열을 끄세요.`, false);
      }
      if (p.reason === 'tables') {
        const props = Array.isArray(p.properties) && p.properties.length ? p.properties : [];
        const pe = props.map(k => (PROPERTIES[k] ?? [k, k])[0]).join(', '), pk = props.map(k => (PROPERTIES[k] ?? [k, k])[1]).join(', ');
        const bodies = Array.isArray(p.bodies) && p.bodies.length ? p.bodies.join(', ') : null;
        return pair(`${who[0]} cannot be solved at second order yet: ${bodies ? `${p.bodies.length === 1 ? 'body' : 'bodies'} ${bodies} ${p.bodies.length === 1 ? 'has' : 'have'}` : 'a body has'} a material whose ${pe || 'properties'} ${props.length === 1 ? 'is a table' : 'are tables'} against temperature, which this version takes at first order only. ${first[0]}give ${props.length === 1 ? 'this property' : 'these properties'} a single value.`,
          `${who[1]}: 아직 2차로 풀 수 없습니다. ${bodies ? `바디 ${bodies}의` : '어느 바디의'} 재료에서 ${pk || '속성'}이 온도에 대한 표인데, 이 버전은 표를 1차로만 받습니다. ${first[1]}이 속성을 값 하나로 주세요.`, false);
      }
      if (p.reason === 'meshes')
        return pair(`${who[0]} cannot be solved at second order: its heat and its structure are on different meshes, and the transfer between them is first order only. ${first[0]}give the heat and the structure the same mesh settings.`,
          `${who[1]}: 2차로 풀 수 없습니다. 열과 구조가 서로 다른 메시에 있는데, 두 메시 사이의 전달은 1차뿐입니다. ${first[1]}열과 구조의 메시 설정을 같게 하세요.`, false);
      return pair(`${who[0]} cannot be solved at second order in this version. Set its element order to first order.`, `${who[1]}: 이 버전에서 2차로 풀 수 없습니다. 요소 차수를 1차로 바꾸세요.`, false);
    }
    case 'CAD_COUPLING': {
      const n = Number.isInteger(p.iterations) ? p.iterations : null;
      const parts = [[p.temperature_change_k, x => `temperature change ${fmt(x)} K`, x => `온도 변화 ${fmt(x)} K`],
        [p.conductivity_change_rel, x => `conductivity change ${fmt(x)}`, x => `전도율 변화 ${fmt(x)}`],
        [p.displacement_change_rel, x => `displacement change ${fmt(x)}`, x => `변위 변화 ${fmt(x)}`]].filter(([x]) => Number.isFinite(x));
      const last = parts.length ? [` (last: ${parts.map(([x, e]) => e(x)).join(', ')})`, `(마지막: ${parts.map(([x, , k]) => k(x)).join(', ')})`] : ['', ''];
      const when = Number.isInteger(p.interval) ? [` in time step ${p.interval}`, ` ${p.interval}번째 시간 단계에서`] : ['', ''];
      return pair(`The coupled solve did not converge${when[0]} within ${n ?? 'its'} iterations${last[0]}. Raise the iteration limit, lower the relaxation, or loosen the temperature tolerance. Nothing was saved.`,
        `연성 해석이${when[1]} 반복 ${n ?? ''}회 안에 수렴하지 않았습니다${last[1]}. 반복 한도를 올리거나, 완화 계수를 낮추거나, 온도 허용 오차를 늘리세요. 아무것도 저장하지 않았습니다.`.replace(/ {2,}/g, ' '), false);
    }
    case 'CAD_ELECTRIC': {
      if (p.reason === 'balance') {
        const x = p.error_rel * 100;
        const pct = Number.isFinite(x) ? `${x < 0.01 ? x.toExponential(1).replace('e+', 'e') : Number(x.toPrecision(2))} %` : null;
        return pair(`The electric solution failed its current and power balance check${pct ? ` (error ${pct})` : ''}. ${RETRY[0]}`,
          `전기 해가 전류·전력 수지 검사를 통과하지 못했습니다${pct ? `(오차 ${pct})` : ''}. ${RETRY[1]}`, false);
      }
      const [en, ko] = (ELECTRIC_REASONS[p.reason] ?? ELECTRIC_REASONS.no_conductor)(p);
      return pair(`This study cannot run: ${en}.`, `이 스터디를 실행할 수 없습니다: ${ko}.`, false);
    }
    case 'CAD_RESULT_LIMIT': {
      const n = x => Number(x).toLocaleString('en-US'), nk = x => Number(x).toLocaleString('ko-KR');
      const has = Number.isFinite(p.values) && Number.isFinite(p.limit);
      // version 16 section 15.6: at element_order 2, the unknowns of the mesh made (3 × (nodes + edges))
      if (p.reason === 'unknowns')
        return pair(`The mesh is made, but second-order elements on it have ${has ? `${n(p.values)} unknowns, more than the ${n(p.limit)} the solver takes` : 'more unknowns than the solver takes'}. ${studyKind === 'buckling' ? 'Use a larger mesh size: a buckling study is solved at second order only.' : 'Use a larger mesh size or element order 1.'}`,
          `메시는 만들었지만 그 위의 2차 요소는 미지수가 ${has ? `${nk(p.values)}개로, 풀이기가 받는 ${nk(p.limit)}개를 넘습니다` : '풀이기가 받는 수를 넘습니다'}. ${studyKind === 'buckling' ? '메시 크기를 키우세요. 좌굴 스터디는 2차로만 풉니다.' : '메시 크기를 키우거나 요소 차수를 1로 하세요.'}`, false);
      // version 14 (cad_document_v14.md section 9): the solve child reached the memory cap while solving
      // ({limit, mechanism, peak_mb}; mechanism and peak_mb null for the listed OpenBLAS abort), no record saved
      if (p.reason === 'memory' && Object.hasOwn(p, 'mechanism')) {
        const lim = Number.isFinite(p.limit), peak = Number.isFinite(p.peak_mb);
        const at = lim ? ` (limit ${n(p.limit)} MB${peak ? `, peak ${n(Math.round(p.peak_mb))} MB` : ''})` : '';
        const atk = lim ? `(한도 ${nk(p.limit)} MB${peak ? `, 최고 ${nk(Math.round(p.peak_mb))} MB` : ''})` : '';
        return pair(`The solve was stopped: it reached the memory the server allows for one run${at}. Nothing was saved. Use a larger mesh size.${SOLVE_LIMIT[0]}`,
          `풀이를 멈췄습니다. 서버가 실행 하나에 허용하는 메모리에 닿았습니다${atk}. 아무것도 저장하지 않았습니다. 메시 크기를 키우세요.${SOLVE_LIMIT[1]}`, false);
      }
      // version 12: the memory of the solve, from the mesh, in MB
      if (p.reason === 'memory')
        return pair(`The mesh is made, but solving it would need more memory than the server allows for one run${has ? ` (${n(p.values)} MB, limit ${n(p.limit)} MB)` : ''}. Use a larger mesh size.${SOLVE_LIMIT[0]}`,
          `메시는 만들었지만 풀려면 서버가 실행 하나에 허용하는 것보다 많은 메모리가 필요합니다${has ? `(${nk(p.values)} MB, 한도 ${nk(p.limit)} MB)` : ''}. 메시 크기를 키우세요.${SOLVE_LIMIT[1]}`, false);
      if (p.reason === 'record')
        return pair(`The saved temperature fields would be too large${has ? ` (${n(p.values)} values, limit ${n(p.limit)})` : ''}. Save fewer times: raise "Save every", or use a larger mesh size.`,
          `저장할 온도장이 너무 큽니다${has ? `(값 ${nk(p.values)}개, 한도 ${nk(p.limit)}개)` : ''}. 저장 간격을 늘려 저장 시각을 줄이거나 메시 크기를 키우세요.`, false);
      return pair(`The temperature history would be too large to solve${has ? ` (${n(p.values)} values, limit ${n(p.limit)})` : ''}. Use fewer time steps or a larger mesh size.`,
        `온도 이력이 너무 커서 풀 수 없습니다${has ? `(값 ${nk(p.values)}개, 한도 ${nk(p.limit)}개)` : ''}. 시간 단계를 줄이거나 메시 크기를 키우세요.`, false);
    }
    case 'CAD_RUN_CANCELLED':
      return pair('The run was cancelled. Nothing was saved; the model is unchanged.', '실행을 취소했습니다. 아무것도 저장하지 않았고 모델은 그대로입니다.', false);
    case 'CAD_RUN_TIMEOUT':
      return pair('The run took longer than the server allows for a study and was stopped. Nothing was saved. Use fewer time steps or a larger mesh size.',
        '실행이 서버가 스터디에 허용하는 시간보다 오래 걸려 멈췄습니다. 아무것도 저장하지 않았습니다. 시간 단계를 줄이거나 메시 크기를 키우세요.', false);
    case 'CAD_HEAT_BUSY':
      return pair('Another 3D computation is running. Try again when it finishes.', '다른 3D 계산이 실행 중입니다. 끝난 뒤에 다시 시도하세요.', false);
    // version 13 (cad_document_v13.md section 11)
    case 'CAD_ASSEMBLY_CONSTRAINTS': {
      const d = cadAssemblyDiagnostics(p);
      return pair(`The assembly must be fully placed before it can be meshed or solved. ${d.en}`, `조립체가 완전히 배치되어야 메시를 만들거나 풀 수 있습니다. ${d.ko}`, false);
    }
    case 'CAD_ASSEMBLY_FACE': {
      const c = (doc?.constraints ?? []).find(x => x.id === p.constraint), kind = c?.kind;
      const [se, sk] = SURFACE_WORDS[p.surface] ?? [String(p.surface ?? 'another surface'), String(p.surface ?? '다른 곡면')];
      const need = kind === 'concentric' ? ['a concentric constraint needs a cylinder or a cone', '동심 구속에는 원기둥면이나 원뿔면이 필요합니다'] : ['a mate needs a planar face', '맞댐 구속에는 평면이 필요합니다'];
      return pair(`Face ${p.face ?? ''} of ${p.constraint ?? 'the constraint'} is ${se}, and ${need[0]}. Pick another face.`.replace(/ {2,}/g, ' '),
        `${p.constraint ?? '구속'}의 면 ${p.face ?? ''}은(는) ${sk}인데, ${need[1]}. 다른 면을 고르세요.`.replace(/ {2,}/g, ' '), false);
    }
    case 'CAD_ASSEMBLY_PLACEMENT': {
      if (p.reason === 'contact')
        return pair(`The faces of ${p.constraint ?? 'a mate'} (${list(p.faces ?? [])}) are not found touching, though the mate puts them in contact. Solve the assembly again; if it persists, the faces may not overlap: pick faces that meet.`,
          `${p.constraint ?? '맞댐'}의 면(${list(p.faces ?? [])})이 맞대도록 되어 있지만 닿아 있지 않습니다. 조립체를 다시 푸세요. 그래도 그러면 두 면이 겹치지 않는 것일 수 있으니 만나는 면을 고르세요.`, false);
      const r = [Number.isFinite(p.residual_mm) ? `${Number(p.residual_mm.toPrecision(3))} mm` : null, Number.isFinite(p.residual_deg) ? `${Number(p.residual_deg.toPrecision(3))}°` : null].filter(Boolean).join(', ');
      return pair(`The stored placements do not satisfy ${p.constraint ?? 'a constraint'}${r ? ` (off by ${r})` : ''}. Solve the assembly again before running.`,
        `저장된 배치가 ${p.constraint ?? '구속'}을(를) 만족하지 않습니다${r ? `(${r} 어긋남)` : ''}. 실행하기 전에 조립체를 다시 푸세요.`, false);
    }
    case 'CAD_ASSEMBLY_LIMIT': {
      const [en, ko] = {instances: ['instances', '인스턴스'], parts: ['part definitions', '부품 정의'], bodies: ['bodies over all instances', '모든 인스턴스의 바디']}[p.reason] ?? ['items', '항목'];
      const has = Number.isFinite(p.count) && Number.isFinite(p.limit);
      return pair(`The assembly has too many ${en}${has ? ` (${p.count}, limit ${p.limit})` : ''}.`, `조립체의 ${ko}이(가) 너무 많습니다${has ? `(${p.count}개, 한도 ${p.limit}개)` : ''}.`, false);
    }
    // version 12 (cad_document_v12.md section 11)
    case 'CAD_COMPARE': {
      const [en, ko] = reason(COMPARE_REASONS, p.reason);
      // a mesh or maps refusal still compares the summaries: only the field maps cannot be compared
      if (p.reason === 'mesh' || p.reason === 'maps') {
        return pair(`The field maps of these two runs cannot be compared: ${en}.`, `이 두 실행의 장 지도는 비교할 수 없습니다: ${ko}.`, false);
      }
      return pair(`These two runs cannot be compared${en ? `: ${en}` : ''}.`, `이 두 실행은 비교할 수 없습니다${ko ? `: ${ko}` : ''}.`, false);
    }
    // version 11 (cad_document_v11.md section 11)
    // version 16 section 18: a study that names the bodies of its elastic solve
    case 'CAD_STUDY_BODIES': {
      const named = (doc?.studies ?? []).find(x => x.id === p.study)?.name, study = named ? `${p.study} (${named})` : (p.study ?? '?');
      // section 18.2: a structural condition on a face that touches a body the study leaves out waits for the contact pairs
      if (p.reason === 'not_built' && p.condition && p.face)
        return pair(`Condition ${p.condition} of study ${study} is on face ${p.face}, which touches a body the study leaves out; a support or load there is not built yet. Move the condition to a face that touches no left-out body, or tick that body under Bodies solved.`,
          `스터디 ${study}의 조건 ${p.condition}이(가) 스터디가 빼는 바디에 닿는 면 ${p.face}에 있습니다. 그곳의 지지나 하중은 아직 만들어지지 않았습니다. 빼낸 바디에 닿지 않는 면으로 조건을 옮기거나, 푸는 바디에서 그 바디를 체크하세요.`, false);
      // section 18: a study that lists its bodies on several meshes (version 15 section 8) is not built
      if (p.reason === 'not_built')
        return pair(`Study ${study} lists the bodies of its elastic solve and is meshed on several meshes (its heat or electric mesh differs from its own); solving on some of the bodies with several meshes is not built yet. Give the study one mesh, or tick every body under Bodies solved.`,
          `스터디 ${study}이(가) 탄성 풀이의 바디를 나열하면서 여러 메시로 나뉩니다(열이나 전기 메시가 자신의 메시와 다름). 여러 메시에서 일부 바디만 푸는 기능은 아직 만들어지지 않았습니다. 스터디에 메시를 하나만 주거나, 푸는 바디에서 모든 바디를 체크하세요.`, false);
      if (p.reason === 'condition')
        return pair(`Condition ${p.condition ?? '?'} has face ${p.face ?? '?'} on ${p.body ?? 'a body'}, which the study leaves out, beside faces on bodies it solves, so its load would be shared over fewer faces than chosen. Take ${p.body ?? 'that body'} into the study, or split the condition by body.`,
          `조건 ${p.condition ?? '?'}은(는) 스터디가 빼는 ${p.body ?? '바디'}에 있는 면 ${p.face ?? '?'}와(과) 푸는 바디의 면을 함께 가져, 하중이 고른 면보다 적은 면에 나뉩니다. ${p.body ?? '그 바디'}을(를) 스터디에 넣거나 조건을 바디별로 나누세요.`, false);
      return null;
    }
    case 'CAD_STRUCTURE_ANCHOR': {
      const bodies = p.bodies ?? [], one = bodies.length === 1;
      const who = bodies.length ? list(bodies) : 'A group of bodies', kwho = bodies.length ? list(bodies) : '바디 묶음';
      // version 17 section 11.6: the supports and the contacts together leave the bodies a rigid motion
      if (p.reason === 'contact_free') {
        const [me, mk] = contactMotions(doc, p.free), names = shownBodies(doc, bodies), who2 = andList(names) || who, kwho2 = names.join(', ') || kwho;
        return pair(`With ${one ? 'its supports and the contacts it touches' : 'their supports and the contacts between them'}, ${who2} can still move${me ? `: ${me}` : ''}. A contact only pushes: it does not hold bodies against sliding along it, turning on it or moving away from it. Add a support along ${(p.free ?? []).length === 1 ? 'this motion' : 'these motions'} (a fixed face, a prescribed displacement or a symmetry plane).`,
          `${kwho2}은(는) 지지 조건과 서로의 접촉만으로는 아직 움직일 수 있습니다${mk ? `: ${mk}` : ''}. 접촉은 밀기만 하므로, 접촉면을 따라 미끄러지거나 그 위에서 돌거나 떨어지는 움직임은 막지 못합니다. 이 움직임을 막는 지지 조건(고정 면, 변위 지정, 대칭면)을 더하세요.`, false);
      }
      if (p.reason === 'rigid') {
        const [fe, fk] = freeWords(p.free);
        return pair(`The supports of ${who} still leave ${one ? 'it' : 'them'} free to move${fe ? `: ${fe}` : ''}. Add a support that holds ${(p.free ?? []).length === 1 ? 'this motion' : 'these motions'}, such as a fixed face or another symmetry plane.`,
          `${kwho}의 지지 조건이 아직 움직임을 막지 못합니다${fk ? `(${fk})` : ''}. 고정 면이나 다른 대칭면처럼 이 움직임을 막는 지지 조건을 더하세요.`, false);
      }
      // version 17 section 11.6: bodies in contact hold each other once one of them is supported; separated ones do not
      const inContact = new Set(bodies), touching = (doc?.interfaces ?? []).some(i => i?.state === 'contact' && (i.bodies ?? []).every(b => inContact.has(b)));
      const tail = touching ? ['Add one to at least one of them: bodies in contact can hold each other through the contact once one of them is supported, but separated bodies each need their own.',
        '그 가운데 적어도 하나에 지지 조건을 더하세요. 접촉한 바디는 하나가 지지되면 접촉으로 서로를 받칠 수 있지만, 분리된 바디는 각자 지지 조건이 필요합니다.']
        : ['Add one; bodies that touch without being bonded each need their own.', '하나를 더하세요. 붙지 않고 맞닿은 바디는 각자 지지 조건이 필요합니다.'];
      return pair(`${who} ${one ? 'has' : 'have'} no support (a fixed support, a prescribed displacement or a symmetry face) on an exposed face, so ${one ? 'it is' : 'they are'} free to move. ${tail[0]}`,
        `${kwho}의 드러난 면에 지지 조건(고정 지지, 변위 지정, 대칭)이 없어 자유롭게 움직입니다. ${tail[1]}`, false);
    }
    case 'CAD_STRUCTURE': {
      // version 17 section 11.9: the refusals of a study with a pair in contact, each with what to do
      const contactWords = contactRefusal(p, doc, studyKind);
      if (contactWords) return pair(contactWords[0], contactWords[1], false);
      // version 17 section 17.8: the refusals of a buckling study, in plain words
      const bucklingWords = bucklingRefusal(p);
      if (bucklingWords) return pair(bucklingWords[0], bucklingWords[1], false);
      if (p.reason === 'balance') {
        const x = p.error_rel * 100;
        const pct = Number.isFinite(x) ? `${x < 0.01 ? x.toExponential(1).replace('e+', 'e') : Number(x.toPrecision(2))} %` : null;
        return pair(`The structural solution failed its force balance or work check${pct ? ` (error ${pct})` : ''}. ${RETRY[0]}`,
          `구조 해가 힘 평형 또는 일 검사를 통과하지 못했습니다${pct ? `(오차 ${pct})` : ''}. ${RETRY[1]}`, false);
      }
      // version 16 section 15.6: an order 2 solve above the direct solver's bound whose iteration was not accepted
      if (p.reason === 'unsolved') {
        const n = x => Number(x).toLocaleString('en-US'), nk = x => Number(x).toLocaleString('ko-KR');
        // the server's fallback rule: the iteration was not accepted and the factorization would pass the memory
        // limit ({unknowns, factor_mb, limit_mb, element_order}); the earlier params named the direct bound instead
        if (Number.isFinite(p.factor_mb) && Number.isFinite(p.limit_mb))
          return pair(`The second-order structural solve did not converge${Number.isFinite(p.unknowns) ? ` on its ${n(p.unknowns)} unknowns` : ''}: its iteration was not accepted, and factoring it would need about ${n(Math.round(p.factor_mb))} MB, over the ${n(Math.round(p.limit_mb))} MB limit. Use a larger mesh size or element order 1.`,
            `2차 구조 해석이 ${Number.isFinite(p.unknowns) ? `미지수 ${nk(p.unknowns)}개에서 ` : ''}수렴하지 않았습니다. 반복 풀이는 받아들여지지 않았고, 직접 풀려면 메모리가 약 ${nk(Math.round(p.factor_mb))} MB 들어 한도 ${nk(Math.round(p.limit_mb))} MB를 넘습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.`, false);
        const has = Number.isFinite(p.unknowns) && Number.isFinite(p.factored_limit);
        return pair(`The second-order structural solve did not converge${has ? `: its ${n(p.unknowns)} unknowns are more than the ${n(p.factored_limit)} solved directly, and the iterative solve was not accepted` : ''}. Use a larger mesh size or element order 1.`,
          `2차 구조 해석이 수렴하지 않았습니다${has ? `. 미지수 ${nk(p.unknowns)}개가 직접 푸는 한도 ${nk(p.factored_limit)}개를 넘고, 반복 풀이는 받아들여지지 않았습니다` : ''}. 메시 크기를 키우거나 요소 차수를 1로 하세요.`, false);
      }
      return pair(`The structural solve failed. ${RETRY[0]}`, `구조 해석이 실패했습니다. ${RETRY[1]}`, false);
    }
    // version 16 section 17.3 (a provisional name): faces with a condition that a curved run would leave straight
    case 'CAD_ELEMENT_SHAPE': {
      const faces = (Array.isArray(p.faces) ? p.faces : []).map(f => typeof f === 'string' ? f : f?.face).filter(Boolean);
      const shown = faces.length ? faces.join(', ') : '';
      const tol = Number.isFinite(p.curve_tolerance_mm) ? Number(Number(p.curve_tolerance_mm).toPrecision(3)) : null;
      return pair(`${faces.length === 1 ? 'A face' : `${faces.length || 'Some'} faces`} with a condition cannot follow the CAD's round surface at this mesh${shown ? ` (${shown})` : ''}: an element would fold, or the CAD gives no exact point there. ${tol !== null ? `Run again with a curve tolerance of ${tol} mm, which divides each circle into twice as many pieces, or use straight edges.` : 'Use straight edges for this study.'}`,
        `조건이 있는 면 ${faces.length ? `${faces.length}개` : ''}가 이 메시에서는 CAD의 둥근 면을 따를 수 없습니다${shown ? `(${shown})` : ''}. 요소가 접히거나 CAD가 그곳의 정확한 점을 주지 않습니다. ${tol !== null ? `곡선 허용오차 ${tol} mm(원마다 조각이 두 배)로 다시 실행하거나 곧은 모서리를 쓰세요.` : '이 스터디에는 곧은 모서리를 쓰세요.'}`, false);
    }
    case 'CAD_CONDITION_SYMMETRY': {
      const [en, ko] = reason(SYMMETRY_REASONS, p.reason);
      return pair(`Face ${p.face ?? ''} of a symmetry condition cannot be held as a symmetry plane: ${en}.`.replace(/ {2,}/g, ' '),
        `대칭 조건의 면 ${p.face ?? ''}은(는) 대칭면으로 붙잡을 수 없습니다: ${ko}.`.replace(/ {2,}/g, ' '), false);
    }
    case 'CAD_CONDITION_INTERFACE':
      return pair(`Face ${p.face ?? ''} is covered by a touching body, so it has no outer part for a condition. Remove it from its condition, or separate or move the bodies.`.replace('  ', ' '),
        `면 ${p.face ?? ''}은(는) 맞닿은 바디에 덮여 조건을 둘 바깥 부분이 없습니다. 조건에서 빼거나 바디를 분리하거나 옮기세요.`.replace('  ', ' '), false);
    case 'CAD_CONDITION_CONFLICT': {
      const faces = p.faces ?? [];
      // version 10: two electric conditions whose faces meet, whatever their values
      const electric = faces.length && faces.every(f => (doc?.conditions ?? []).some(c => ELECTRIC_KINDS[c.kind] && c.faces.includes(f)));
      const structural = faces.length && faces.every(f => (doc?.conditions ?? []).some(c => STRUCTURAL_KINDS[c.kind] && c.faces.includes(f)));
      if (structural)
        return pair(`Faces ${list(faces)} belong to supports that meet at an edge or a point and hold a displacement component at different values there. Give them the same values, or make one of them free in that component.`,
          `면 ${list(faces)}은(는) 모서리나 점에서 만나는 지지 조건에 속하는데, 그곳에서 같은 변위 성분을 서로 다른 값으로 붙잡습니다. 같은 값을 주거나 한쪽에서 그 성분을 풀어 주세요.`, false);
      if (electric)
        return pair(`Faces ${list(faces)} belong to two electric conditions that meet at an edge or a point; each electrode must stand apart so that it reports its own current. Put the faces in one condition, or leave a gap between them.`,
          `면 ${list(faces)}은(는) 모서리나 점에서 만나는 두 전기 조건에 속합니다. 전극마다 자기 전류를 알 수 있도록 떨어져 있어야 합니다. 두 면을 한 조건에 넣거나 사이를 띄우세요.`, false);
      return pair(`Faces ${list(faces)} have different fixed temperatures and meet at an edge or a point. Give them the same temperature, or make one of them another kind.`,
        `면 ${list(faces)}에 서로 다른 고정 온도가 있고 모서리나 점에서 만납니다. 같은 온도를 주거나 한쪽을 다른 종류로 바꾸세요.`, false);
    }
    case 'CAD_HEAT':
      // a solve child that ended without answering (cad_memory.worker_refusal): the error its stderr gave, and a
      // galerkin that does not match this simcase named as such; the English as the server writes it
      if (p.reason === 'worker_failed' && typeof p.error === 'string') {
        const g = p.galerkin;
        if (g && typeof g === 'object') {
          const same = g.installed != null && g.required === `galerkin==${g.installed}`;
          const en = same ? `the installed galerkin ${g.installed} is an older build than this simcase needs`
            : `the installed galerkin ${g.installed ?? '(unknown version)'} does not match this simcase, which needs ${g.required ?? 'its own galerkin'}`;
          const ko = same ? `설치된 galerkin ${g.installed}은(는) 이 simcase가 필요로 하는 것보다 오래된 빌드입니다`
            : `설치된 galerkin ${g.installed ?? '(버전 모름)'}이(가) 이 simcase에 맞지 않습니다(${g.required ?? '함께 나온 galerkin'} 필요)`;
          return pair(`The study worker did not finish: ${en}; reinstall them together (${p.error}).`,
            `스터디 작업이 끝나지 않았습니다: ${ko}. 둘을 함께 다시 설치하세요(${p.error}).`, false);
        }
        return pair(`The study worker did not finish: ${p.error}.`, `스터디 작업이 끝나지 않았습니다: ${p.error}.`, false);
      }
      if (p.reason === 'balance') {
        // error_rel: |Σ nodal heat| / Σ |nodal heat|, refused above 1e-10, so usually tiny: shown in
        // percent, in scientific notation below 0.01 %
        const x = p.error_rel * 100;
        const pct = Number.isFinite(x) ? `${x < 0.01 ? x.toExponential(1).replace('e+', 'e') : Number(x.toPrecision(2))} %` : null;
        // version 10: a transient solve names the first interval that failed
        const at = Number.isInteger(p.interval) ? [` in time step ${p.interval}`, ` ${p.interval}번째 시간 단계에서`] : ['', ''];
        return pair(`The solution failed its heat balance check${at[0]}${pct ? ` (error ${pct})` : ''}. ${RETRY[0]}`,
          `${at[1] ? `해가${at[1]}` : '해의'} 열수지 검사를 통과하지 못했습니다${pct ? `(오차 ${pct})` : ''}. ${RETRY[1]}`, false);
      }
      // version 16 section 28.3: a second-order steady heat whose iteration was not accepted and whose factorization
      // does not fit the memory limit, or could not be counted within it (factor_check)
      if (p.reason === 'unsolved') {
        // the Korean is the contract's (section 28.3), as the English is the server's message
        const n = x => Number(x).toLocaleString('en-US'), nk = x => Number(x).toLocaleString('ko-KR');
        const mb = x => n(Math.round(x)), mbk = x => nk(Math.round(x));
        // the preconditioner in the record line's words (workspace-cad-element-order.mjs): AMG, diagonal; another as written
        const raw = typeof p.preconditioner === 'string' && p.preconditioner ? p.preconditioner : null;
        const pre = raw === null ? null : ({amg: ['AMG', 'AMG'], diagonal: ['diagonal', '대각']}[raw] ?? [raw, raw]);
        const its = pre ? [`its iteration (${pre[0]} preconditioner) was not accepted`, `반복 풀이(${pre[1]} 전처리)는 받아들여지지 않았고`]
          : ['its iteration was not accepted', '반복 풀이는 받아들여지지 않았고'];
        const of = Number.isFinite(p.unknowns) ? [` of ${n(p.unknowns)} second-order unknowns`, `2차 미지수 ${nk(p.unknowns)}개의`] : [' of second-order unknowns', '2차'];
        const lim = Number.isFinite(p.limit_mb);
        const tail = p.factor_check === 'referee_failed' && lim
          ? [`, and its factorization's size could not be counted within the ${mb(p.limit_mb)} MB memory limit`, `, 직접 풀이의 크기를 메모리 한도 ${mbk(p.limit_mb)} MB 안에서 셀 수 없었습니다`]
          : Number.isFinite(p.factor_mb) && lim
            ? [`, and factoring it would need ${p.factor_check === 'referee_capped' ? 'more than' : 'about'} ${mb(p.factor_mb)} MB, over the ${mb(p.limit_mb)} MB memory limit`,
              p.factor_check === 'referee_capped' ? `, 직접 풀려면 메모리가 ${mbk(p.factor_mb)} MB보다 더 들어 한도 ${mbk(p.limit_mb)} MB를 넘습니다`
                : `, 직접 풀려면 메모리가 약 ${mbk(p.factor_mb)} MB 들어 한도 ${mbk(p.limit_mb)} MB를 넘습니다`]
            : ['', ''];
        return pair(`The heat system${of[0]} was not solved: ${its[0]}${tail[0]}. Use a larger mesh size or element order 1.`,
          `${of[1]} 열 방정식을 풀지 못했습니다. ${tail[1] ? `${its[1]}${tail[1]}` : its[1].replace(/고$/, '습니다')}. 메시 크기를 키우거나 요소 차수를 1로 하세요.`, false);
      }
      return null;
    case 'CAD_HEAT_ANCHOR': {
      const bodies = p.bodies ?? [];
      if (!bodies.length) return pair('Assign a fixed temperature or convection to an outer face before solving.', '해석하기 전에 바깥 면에 고정 온도나 대류를 지정하세요.', false);
      return pair(`${list(bodies)} ${bodies.length === 1 ? 'has' : 'have'} no face with a fixed temperature or convection, so the temperature is not determined. Add one to ${bodies.length === 1 ? 'one of its' : 'one of their'} exposed faces.`,
        `${list(bodies)}에는 고정 온도나 대류가 있는 면이 없어 온도가 정해지지 않습니다. 드러난 면 하나에 지정하세요.`, false);
    }
    case 'CAD_CONDITION_OVERLAP': {
      if (p.kind) {
        const [en, ko] = kindWords(p.kind);
        return pair(`Face ${p.face} already has a ${en} condition, ${p.condition}. Remove it from that condition first, or choose Replace.`,
          `면 ${p.face}에는 이미 ${ko} 조건 ${p.condition}이(가) 있습니다. 먼저 그 조건에서 빼거나 바꾸기를 고르세요.`);
      }
      return pair(`Face ${p.face} belongs to condition ${p.condition}. Edit the whole condition, or remove these faces from it first.`,
        `면 ${p.face}은(는) 조건 ${p.condition}에 속합니다. 조건 전체를 고치거나, 먼저 그 조건에서 이 면들을 빼세요.`);
    }
    case 'CAD_PLANE_INVALID':
      return pair(`The workplane needs nonzero, perpendicular x and normal axes${where[0]}.`, `작업 평면의 x축과 법선은 0이 아니고 서로 수직이어야 합니다${where[1]}.`);
    case 'CAD_RANGE': {
      // version 16 sections 5 and 6: a repair's gap, a defeature's sizes, an enclosure's margin
      const v16 = /^\/commands\/(\d+)\/(gap_mm|holes_mm|fillets_mm|chamfers_mm|margin)(\/|$)/.exec(path ?? '');
      if (v16) {
        const c = doc?.commands?.[Number(v16[1])], of = c?.id ? [` of ${c.id}`, `${c.id}의 `] : ['', ''];
        if (v16[2] === 'gap_mm') return pair(`The sewing gap${of[0]} must be more than 0 and at most 1 mm.`, `${of[1]}꿰매기 틈은 0보다 크고 1 mm 이하여야 합니다.`);
        if (v16[2] === 'margin') return pair(`The margin${of[0]} must be from 0 to 1,000,000 mm${Number.isFinite(p.value_mm) ? ` (it is ${fmt(p.value_mm)} mm)` : ''}.`, `${of[1]}여백은 0~1,000,000 mm여야 합니다${Number.isFinite(p.value_mm) ? `(지금 ${fmt(p.value_mm)} mm)` : ''}.`);
        const k = {holes_mm: ['hole diameter', '구멍 지름은'], fillets_mm: ['fillet radius', '필렛 반지름은'], chamfers_mm: ['chamfer width', '모따기 너비는']}[v16[2]];
        return pair(`The largest ${k[0]}${of[0]} must be more than 0 and at most the body's diagonal.`, `${of[1]}가장 큰 ${k[1]} 0보다 크고 바디의 대각선 길이 이하여야 합니다.`);
      }
      // version 16 section 4.1: an import's colour value
      if (/\/commands\/\d+\/appearance\/color\/\d+$/.test(path ?? ''))
        return pair(`Each value of the import's colour must be from 0 to 1${where[0]}.`, `가져오기 색의 각 값은 0~1이어야 합니다${where[1]}.`);
      // version 14: a table's temperature or value, a coupling field (cad_document_v14.md sections 3 to 5)
      const tr = /^\/materials\/\d+\/(\w+)\/(kelvin|values)\/\d+$/.exec(path ?? '');
      if (tr && TABLE_PROPERTIES.includes(tr[1])) {
        const r = tr[2] === 'kelvin' ? ['from 1 to 5000 K', '1~5000 K'] : TABLE_RANGES[tr[1]];
        return pair(`${capital(at.en)} is outside its range: ${r[0]}.`, `${at.ko}이(가) 범위를 벗어났습니다: ${r[1]}.`);
      }
      // version 15: a study's mesh setting, with the run request's range (version 9 section 7, version 12 section 8)
      const mr = /^\/studies\/\d+\/(?:mesh|electric_mesh|heat_mesh)\/(h_mm|curve_tolerance_mm)$/.exec(path ?? '');
      if (mr && at) return mr[1] === 'h_mm'
        ? pair(`${capital(at.en)} must be above 0 mm and at least the curve tolerance that mesh uses (its own, or the run's).`, `${at.ko}${subject(at.ko)} 0 mm보다 크고 그 메시가 쓰는 곡선 허용 오차(자신의 값 또는 실행의 값) 이상이어야 합니다.`)
        : pair(`${capital(at.en)} must be above 0 mm and at most the element size of that mesh.`, `${at.ko}${subject(at.ko)} 0 mm보다 크고 그 메시의 요소 크기 이하여야 합니다.`);
      const cr = /^\/studies\/\d+\/coupling\/(\w+)$/.exec(path ?? '');
      if (cr && COUPLING_FIELDS[cr[1]]) return pair(`${capital(at.en)} is outside its range: ${COUPLING_FIELDS[cr[1]][2]}.`, `${at.ko}이(가) 범위를 벗어났습니다: ${COUPLING_FIELDS[cr[1]][3]}.`);
      // version 12: a sweep value, checked by the range of the field it is written to
      const sv = /^\/studies\/(\d+)\/values\/(\d+)$/.exec(path ?? '');
      if (sv) {
        const sweep = doc?.studies?.[Number(sv[1])], key = sweep?.parameter?.key, k = Number(sv[2]) + 1;
        const field = key ? FIELDS[key] : null, v = sweep?.values?.[Number(sv[2])];
        const value = Number.isFinite(v) ? ` (${v})` : '';
        if (field) return pair(`Value ${k}${value} of ${at?.en ?? 'the sweep'} is outside the range of the ${field[0]}: ${field[2]}.`, `${at?.ko ?? '훑기'}의 ${k}번째 값${value}이(가) ${field[1]}의 범위를 벗어났습니다: ${field[3]}.`);
        return pair(`Value ${k}${value} of ${at?.en ?? 'the sweep'} is outside the range of the field it is written to${key === 'count' ? ', or is not a whole number' : ''}.`,
          `${at?.ko ?? '훑기'}의 ${k}번째 값${value}이(가) 쓰일 칸의 범위를 벗어났습니다${key === 'count' ? '(또는 정수가 아닙니다)' : ''}.`);
      }
      const rc = /^\/commands\/(\d+)\/(?:path\/)?(\w+)$/.exec(path ?? ''), v8f = rc && V8_RANGES[`${doc?.commands?.[Number(rc[1])]?.op}/${rc[2]}`];
      if (v8f) return pair(`The ${v8f[0]} is outside its range${where[0]}: ${v8f[2]}.`, `${v8f[1]} 값이 허용 범위를 벗어났습니다${where[1]}: ${v8f[3]}.`);
      const field = FIELDS[String(path ?? '').split('/').at(-1)];
      if (field) return pair(`The ${field[0]} is outside its range${where[0]}: ${field[2]}.`, `${field[1]} 값이 허용 범위를 벗어났습니다${where[1]}: ${field[3]}.`);
      return pair(`A value is outside its bounds${where[0]}: lengths 0.00001–1,000,000 mm, angles (0, 360] for a revolve and (0, 180) for an angle constraint.`,
        `값이 허용 범위를 벗어났습니다${where[1]}. 길이는 0.00001~1,000,000 mm, 회전 각도는 0 초과 360 이하, 각도 구속은 0 초과 180 미만입니다.`);
    }
    case 'CAD_ID_UNKNOWN':
      if (path === '/study') return pair('The study of this run no longer exists in the model. Choose another study.', '이 실행의 스터디가 모델에 더 이상 없습니다. 다른 스터디를 고르세요.', false);
      // version 12: what a sweep runs or varies
      if (/^\/studies\/\d+\/study$/.test(path ?? ''))
        return pair(`The study that ${at?.en ?? 'the sweep'} runs does not exist. Choose a study of the model, or the steady heat.`,
          `${at?.ko ?? '훑기'}이(가) 실행할 스터디가 없습니다. 모델의 스터디나 정상 열을 고르세요.`);
      if (/^\/studies\/\d+\/parameter\//.test(path ?? ''))
        return pair(`The ${String(path).split('/').at(-1)} that ${at?.en ?? 'the sweep'} varies does not exist in the model. Choose its parameter again.`,
          `${at?.ko ?? '훑기'}이(가) 바꾸는 ${String(path).split('/').at(-1)}이(가) 모델에 없습니다. 매개변수를 다시 고르세요.`);
      if (/^\/studies\/\d+\/heat$/.test(path ?? ''))
        return pair(`The heat study of ${at?.en ?? 'a thermo-structural study'} does not exist. Choose a transient heat or Joule study, or the steady heat.`,
          `${at?.ko ?? '열-구조 스터디'}의 열 스터디가 없습니다. 과도 열이나 줄 발열 스터디, 또는 정상 열을 고르세요.`);
      return pair(`An entry refers to an ID that does not exist${where[0]}.`, `없는 ID를 참조합니다${where[1]}.`);
    case 'CAD_ID_INVALID':
      return pair(`An ID is not valid${where[0]}: 1 to 64 characters from A–Z, a–z, 0–9, _, . and -.`, `ID가 올바르지 않습니다${where[1]}. A–Z, a–z, 0–9, _, ., - 중 1~64자여야 합니다.`);
    case 'CAD_ID_DUPLICATE':
      return pair(`Two entities have the same ID${where[0]}.`, `두 항목의 ID가 같습니다${where[1]}.`);
    case 'CAD_SCHEMA':
    {
      // version 16 section 4.1: how an import's surfaces are read, its display name and colour
      if (/\/commands\/\d+\/surfaces$/.test(path ?? ''))
        return pair(`An import's surfaces are "analytic" (revolved lines read as the cylinders, cones and planes they are) or left out, from document version ${CAD_SURFACES_VERSION} on${where[0]}.`,
          `가져오기의 surfaces는 "analytic"(회전 직선을 원래의 원기둥·원뿔·평면으로 읽음)이거나 비워 두며, 문서 버전 ${CAD_SURFACES_VERSION}부터 씁니다${where[1]}.`);
      if (/\/commands\/\d+\/name$/.test(path ?? ''))
        return pair(`The import's name must be 1 to 80 characters, not only spaces${where[0]}.`, `가져오기 이름은 공백만이 아닌 1~80자여야 합니다${where[1]}.`);
      if (/\/commands\/\d+\/appearance(\/.*)?$/.test(path ?? ''))
        return pair(`The import's appearance must be {"color": [r, g, b]}, three numbers from 0 to 1${where[0]}.`, `가져오기의 표시 설정(appearance)은 0~1의 수 세 개로 된 {"color": [r, g, b]}여야 합니다${where[1]}.`);
      // version 14: a temperature table (section 4) and a study's coupling (section 5)
      const tp = /^\/materials\/\d+\/(\w+)(?:\/(kelvin|values)\/\d+)?$/.exec(path ?? '');
      if (tp && TABLE_PROPERTIES.includes(tp[1]) && at) {
        if (!tp[2]) return pair(`${capital(at.en)} must be a number or a table of 2 to 64 points: "kelvin" then "values", as many values as temperatures.`,
          `${at.ko}${subject(at.ko)} 수이거나 점 2~64개의 표여야 합니다. "kelvin", "values" 순서이고 값의 수는 온도의 수와 같아야 합니다.`);
        if (tp[2] === 'values') return pair(`${capital(at.en)} must be a number.`, `${at.ko}${subject(at.ko)} 수여야 합니다.`);
        return pair(`${capital(at.en)} must be a number above the temperature before it; the temperatures of a table increase.`,
          `${at.ko}${subject(at.ko)} 앞 점의 온도보다 큰 수여야 합니다. 표의 온도는 커지는 순서입니다.`);
      }
      // a table on a property that takes none (density, specific heat, thermal conductivity, Poisson's ratio)
      const np = /^\/materials\/(\d+)\/(\w+)$/.exec(path ?? '');
      if (np && doc?.version >= 14 && PROPERTIES[np[2]] && !TABLE_PROPERTIES.includes(np[2]) && at) {
        const [pe, pk] = PROPERTIES[np[2]];
        return pair(`The ${pe} of ${at.en} must be a number: only the electrical conductivity, Young's modulus and thermal expansion take a table against temperature.`,
          `${at.ko}의 ${pk}${subject(pk)} 수여야 합니다. 온도에 대한 표는 전기 전도율, 영률, 열팽창 계수만 씁니다.`);
      }
      // version 15: a study's mesh settings (section 5)
      const ms = /^\/studies\/(\d+)\/(mesh|electric_mesh|heat_mesh)(?:\/(\w+))?$/.exec(path ?? '');
      if (ms && at) {
        if (ms[3]) return pair(`${capital(at.en)} must be a number.`, `${at.ko}${subject(at.ko)} 수여야 합니다.`);
        const st = doc?.studies?.[Number(ms[1])], who = cadPathSubject(doc, `/studies/${ms[1]}`) ?? {en: 'this study', ko: '이 스터디'};
        if (st?.kind === 'sweep')
          return pair(`A sweep takes no mesh settings; each point is meshed with the settings of the study it runs. Set them on that study.`,
            `훑기에는 메시 설정을 쓰지 않습니다. 각 점은 실행하는 스터디의 설정으로 메시를 만듭니다. 그 스터디에서 정하세요.`);
        if (ms[2] === 'electric_mesh' && st && st.kind !== 'joule')
          return pair(`Only a Joule study takes an electric mesh; ${who.en} does not.`, `전기 메시는 줄 발열 스터디만 씁니다. ${who.ko}에는 쓸 수 없습니다.`);
        if (ms[2] === 'heat_mesh' && st && st.kind !== 'thermo_structural')
          return pair(`Only a thermo-structural study takes a heat mesh; ${who.en} does not.`, `열 메시는 열-구조 스터디만 씁니다. ${who.ko}에는 쓸 수 없습니다.`);
        if (ms[2] === 'heat_mesh' && st?.heat)
          return pair(`${capital(who.en)} takes its temperature from heat study ${st.heat}, which is meshed with its own settings: set the mesh there, not a heat mesh here.`,
            `${who.ko}은(는) 열 스터디 ${st.heat}의 온도를 쓰고, 그 스터디는 자신의 설정으로 메시를 만듭니다. 여기에 열 메시를 두지 말고 그 스터디에서 메시를 정하세요.`);
        return pair(`${capital(at.en)} takes only the element size (h_mm) and the curve tolerance (curve_tolerance_mm), in this order, as numbers.`,
          `${at.ko}에는 요소 크기(h_mm)와 곡선 허용 오차(curve_tolerance_mm)만 이 순서로, 수로 씁니다.`);
      }
      const cs = /^\/studies\/(\d+)\/coupling(?:\/(\w+))?$/.exec(path ?? '');
      if (cs && at) {
        const field = COUPLING_FIELDS[cs[2]];
        if (field) return pair(`${capital(at.en)} must be ${field[4]}.`, `${at.ko}${subject(at.ko)} ${{tolerance_k: '수', relaxation: '수', iterations: '정수', thermoelastic: '켜기나 끄기(true 또는 false)'}[cs[2]]}여야 합니다.`);
        const kind = doc?.studies?.[Number(cs[1])]?.kind;
        const takes = kind === 'joule' ? ['the temperature tolerance, the iteration limit and the relaxation', '온도 허용 오차, 반복 한도, 완화 계수']
          : kind === 'thermo_structural' ? ['the thermoelastic heat, the temperature tolerance, the iteration limit and the relaxation', '열탄성 발열, 온도 허용 오차, 반복 한도, 완화 계수'] : null;
        return takes ? pair(`${capital(at.en)} takes ${takes[0]}, in this order.`, `${at.ko}에는 ${takes[1]}만 이 순서로 씁니다.`)
          : pair(`Only a Joule or a thermo-structural study takes a coupling; ${at.en.replace(/^the coupling of /, '')} does not.`, `연성은 줄 발열이나 열-구조 스터디만 씁니다. ${at.ko.replace(/의 연성$/, '')}에는 쓸 수 없습니다.`);
      }
    }
    // otherwise the rules of versions 12 and earlier
      // version 12: a sweep's values: the list, or one value that is not a number, not above the one
      // before it, or not whole for a count (cad_document_v12.md section 5)
      if (/^\/studies\/\d+\/values$/.test(path ?? ''))
        return pair(`${at ? capital(at.en) : 'A sweep'} needs a list of 2 to 16 values.`, `${at?.ko ?? '훑기'}에는 값 2~16개의 목록이 필요합니다.`);
      const sv = /^\/studies\/(\d+)\/values\/(\d+)$/.exec(path ?? '');
      if (sv) {
        const k = Number(sv[2]) + 1, count = doc?.studies?.[Number(sv[1])]?.parameter?.key === 'count';
        return pair(`Value ${k} of ${at?.en ?? 'the sweep'} must be a number${count ? ' and a whole number' : ''} greater than the value before it; the values are distinct and increasing.`,
          `${at?.ko ?? '훑기'}의 ${k}번째 값은 ${count ? '정수이고 ' : ''}앞의 값보다 큰 수여야 합니다. 값은 서로 다르고 커지는 순서입니다.`);
      }
      // version 12: a sweep that runs a sweep, or a parameter key its target does not take
      if (/^\/studies\/\d+\/study$/.test(path ?? ''))
        return pair(`${at ? capital(at.en) : 'A sweep'} cannot run another sweep. Choose a study of another kind, or the steady heat.`,
          `${at?.ko ?? '훑기'}은(는) 다른 훑기를 실행할 수 없습니다. 다른 종류의 스터디나 정상 열을 고르세요.`);
      if (/^\/studies\/\d+\/parameter\//.test(path ?? ''))
        return pair(`${at ? capital(at.en) : 'A sweep'} names a parameter that its target does not have. Choose its parameter again.`,
          `${at?.ko ?? '훑기'}이(가) 대상에 없는 매개변수를 가리킵니다. 매개변수를 다시 고르세요.`);
      // version 11: a heat that names a study of another kind
      if (/^\/studies\/\d+\/heat$/.test(path ?? ''))
        return pair(`The heat study of ${at?.en ?? 'a thermo-structural study'} must be a transient heat or Joule study.`,
          `${at?.ko ?? '열-구조 스터디'}의 열 스터디는 과도 열이나 줄 발열 스터디여야 합니다.`);
      if (/^\/conditions\/\d+$/.test(path ?? '') && doc?.conditions?.[Number(path.split('/')[2])]?.kind === 'displacement')
        return pair(`A prescribed displacement needs at least one of its x, y and z components${where[0]}.`, `변위 지정에는 x, y, z 성분이 하나 이상 있어야 합니다${where[1]}.`);
      // the walk of batch 13: a list over its limit (the reader gives its length and the limit) says both
      if (Number.isFinite(p.count) && Number.isFinite(p.limit) && p.count > p.limit) {
        const [en, ko] = listLimitWords(path, p.count, p.limit, doc);
        return pair(en, ko);
      }
      return pair(`The CAD document has an unknown, missing or wrongly typed entry${where[0]}.`, `CAD 문서에 모르는 항목, 빠진 항목 또는 형식이 틀린 항목이 있습니다${where[1]}.`);
    case 'CAD_SIZE': {
      // version 7 section 10; version 16 section 4.2.4: an assembly built from a file, refused before any part is read
      const kib = Number.isFinite(Number(p.bytes)) ? (Number(p.bytes) / 1024).toFixed(1) : null;
      if (kib)
        return pair(`The assembly would hold ${kib} KiB without the file's text, more than the 128 KiB a model holds: often very many long names, a Korean character taking 3 bytes. Shorten the names in the CAD program, or import the solids you need into a part.`,
          `조립체가 파일 내용을 빼고도 ${kib} KiB가 되어, 모델이 담는 128 KiB를 넘습니다. 흔히 긴 이름이 매우 많을 때이며, 한글은 글자마다 3바이트입니다. CAD 프로그램에서 이름을 줄이거나, 필요한 솔리드만 한 부품으로 가져오세요.`, false);
      return pair('The CAD document exceeds 128 KiB without its files\' text.', 'CAD 문서가 파일 내용을 빼고도 128 KiB를 넘습니다.');
    }
    case 'CAD_UNIT':
      return pair('The length unit must be mm, cm, m or in.', '길이 단위는 mm, cm, m, in 중 하나여야 합니다.');
    case 'CAD_VERSION': {
      // the server's worker, not the document (cad_replay.worker_mismatch and worker_lacks): both sides, and what to do
      const short = k => String(k ?? '?').slice(0, 12);
      if (p.reason === 'worker')
        return pair(`The installed CAD worker does not match this Studio server: it answers protocol ${p.protocol} and kernel ${short(p.kernel)}, and this server needs protocol ${p.expected_protocol} and kernel ${short(p.expected_kernel)}.${found[0]} ${WORKER_INSTALL[0]}`,
          `설치된 CAD 작업기가 이 Studio 서버와 맞지 않습니다: 작업기는 프로토콜 ${p.protocol}, 커널 ${short(p.kernel)}로 답하고, 이 서버에는 프로토콜 ${p.expected_protocol}, 커널 ${short(p.expected_kernel)}이(가) 필요합니다.${found[1]} ${WORKER_INSTALL[1]}`, false);
      if (p.reason === 'worker_feature') {
        const [en, ko] = p.feature === 'edge_points' ? ['gives no points for curved edges', '휘어진 모서리의 점을 주지 않습니다']
          : p.feature === 'contact_pairs' ? ['gives no pairs of faces in its contacts', '접촉의 면 짝을 주지 않습니다']
          : p.feature === 'listing' ? ['lists a file\'s solids without the keys of CAD document version 16', 'CAD 문서 버전 16의 키 없이 파일의 솔리드를 나열합니다']
          : ['lacks the planar boundary adapter', '평면 경계 변환기가 없습니다'];
        return pair(`The installed CAD worker ${en}.${found[0]} ${WORKER_INSTALL[0]}`, `설치된 CAD 작업기가 ${ko}.${found[1]} ${WORKER_INSTALL[1]}`, false);
      }
      return pair('This CAD document version is not supported.', '지원하지 않는 CAD 문서 버전입니다.', false);
    }
    case 'CAD_VERSION_NEWER':
      return pair('This CAD document was written by a newer Studio. Open it in a newer Studio.', '더 새로운 Studio에서 저장한 CAD 문서입니다. 새 Studio에서 여세요.', false);
    default:
      return null;
  }
}

/**
 * The notice of a feature edit that removed body entries (cad_document_v6.md section 7): it names
 * each body and the material it had, read from the document before the edit. Not a refusal: the edit
 * is recorded. removed: the body entries the operation returned. Null when nothing was removed.
 */
/**
 * The notice of an edit that took bodies out of studies' `bodies` (cad_document_v16.md section 18.1), {en, ko} or
 * null: `studies` the notice's [{study, name, bodies, emptied}]. A study whose list went says in words that it now
 * takes every body, so that the change is not missed.
 */
export function cadStudyBodiesNotice(studies) {
  const items = (studies ?? []).filter(s => s?.study && (s.bodies ?? []).length);
  if (!items.length) return null;
  const en = [], ko = [];
  for (const s of items) {
    const name = s.name ? `${s.name} (${s.study})` : s.study, gone = list(s.bodies);
    if (s.emptied) {
      en.push(`Study ${name} now takes every body: the bodies it named are gone (${gone}).`);
      ko.push(`연구 ${name}은(는) 이제 모든 바디를 씁니다: 지정했던 바디가 없어졌습니다(${gone}).`);
    } else {
      en.push(`Study ${name} no longer names ${gone}, since ${s.bodies.length === 1 ? 'that body no longer exists' : 'those bodies no longer exist'}.`);
      ko.push(`연구 ${name}은(는) 더 이상 ${gone}을(를) 지정하지 않습니다. 그 바디가 더 이상 없기 때문입니다.`);
    }
  }
  return {en: en.join(' '), ko: ko.join(' ')};
}

export function cadRemovedNotice(removed, before) {
  const entries = (removed ?? []).filter(e => e?.body);
  if (!entries.length) return null;
  const material = id => (before?.materials ?? []).find(m => m.id === id);
  const one = (e, lang) => {
    const m = e.material ? material(e.material) : null, name = m?.name ? `${m.name}, ${m.id}` : e.material;
    return name ? (lang === 'en' ? `${e.body} (material ${name})` : `${e.body}(재료 ${name})`) : e.body;
  };
  const en = entries.map(e => one(e, 'en')).join(', '), ko = entries.map(e => one(e, 'ko')).join(', ');
  return {en: `This edit removed the settings of ${en}, since ${entries.length === 1 ? 'that body no longer exists' : 'those bodies no longer exist'}. Undo restores them.`,
    ko: `이 편집으로 ${ko}의 설정을 지웠습니다. 그 바디가 더 이상 없기 때문입니다. 실행 취소로 되돌릴 수 있습니다.`};
}

/**
 * The notice after Replace (section 6): the conditions the selected faces left, from Studio's own
 * plan [{face, condition, kind}]; null when they left none.
 */
export function cadReplaceNotice(others) {
  if (!others?.length) return null;
  const en = others.map(o => `${o.face} from ${o.condition} (${kindWords(o.kind)[0]})`).join(', ');
  const ko = others.map(o => `${o.face}: ${o.condition}(${kindWords(o.kind)[1]})`).join(', ');
  return {en: `Replace took ${others.length === 1 ? 'this face out of its earlier condition' : 'these faces out of their earlier conditions'}: ${en}. Undo puts ${others.length === 1 ? 'it' : 'them'} back.`,
    ko: `바꾸기로 면을 이전 조건에서 뺐습니다. ${ko}. 실행 취소로 되돌릴 수 있습니다.`};
}

/** Show text {en, ko} in element: English in the page, Korean through the language switch. */
export function cadText(element, text) {
  element.textContent = text.en;
  element.setAttribute('data-cad-ko', text.ko);
  return element;
}

/**
 * Stage 14 (version 16 section 9): the entries of a CAD_REF_UNRESOLVED refusal's `params.conditions`, each
 * {id, kind, faces, total}: the condition's faces that no longer resolve, in its own order, and how many faces it
 * has in `doc`; null unless every entry is {id, faces} with at least one face (a refusal without them is worded as before).
 */
export function unresolvedConditions(params, doc) {
  const entries = params?.conditions;
  if (!Array.isArray(entries) || !entries.length) return null;
  const out = [];
  for (const e of entries) {
    if (!e || typeof e.id !== 'string' || !Array.isArray(e.faces) || !e.faces.length || !e.faces.every(f => typeof f === 'string')) return null;
    const c = (doc?.conditions ?? []).find(x => x.id === e.id);
    out.push({id: e.id, kind: c?.kind ?? null, faces: [...e.faces], total: c?.faces?.length ?? null});
  }
  return out;
}

/** The words of an unresolved-conditions refusal: how many faces the change removes, per condition, and what can be
 * done. Null when the params do not name conditions. */
export function unresolvedConditionsText(params, doc) {
  const list = unresolvedConditions(params, doc);
  if (!list) return null;
  const n = list.reduce((k, c) => k + c.faces.length, 0);
  const of = c => [c.kind ? kindWords(c.kind)[0] : 'condition', c.kind ? kindWords(c.kind)[1] : '조건'];
  const en = list.map(c => `${c.faces.length} of ${of(c)[0]} (${c.id})`).join(', ');
  const ko = list.map(c => `${of(c)[1]}(${c.id}) ${c.faces.length}개`).join(', ');
  return {
    en: `This change removes ${n} ${n === 1 ? 'face' : 'faces'} that ${list.length === 1 && n === 1 ? 'a condition uses' : 'conditions use'}: ${en}. Change it so that these faces stay, or take them out of the conditions first.`,
    ko: `이 변경은 조건이 쓰는 면 ${n}개를 없앱니다: ${ko}. 이 면들이 남도록 변경을 바꾸거나, 먼저 조건에서 빼세요.`,
  };
}

// version 16 section 4.4: the repair feature (section 5.1) sews gaps of at most this many millimetres
export const REPAIR_GAP_LIMIT_MM = 1;
const mmText = x => String(Number(Number(x).toPrecision(3)));
/**
 * What an open solid or a face set of a listing is and what is missing, [en, ko], from its open_kind,
 * free_edges, largest_gap_mm, loops and repairable_at_mm (contract version 16 section 4.4). The repair gap
 * is the worker's estimate, not a sewing it tried, and is worded so (the user's decision of 2026-12-22).
 */
export function openShellWords(p) {
  if (p.open_kind === 'surface_model')
    return ['Surface model: the file gives these faces as a set of surfaces, not as a solid, so there is no shell to close and no volume. Export the part from its CAD program as a solid.',
      '곡면 모델: 파일이 이 면들을 솔리드가 아닌 곡면 묶음으로 줍니다. 닫을 셸도 부피도 없습니다. 원래 CAD 프로그램에서 부품을 솔리드로 내보내세요.'];
  const loops = Array.isArray(p.loops) ? p.loops.filter(l => Number.isFinite(l?.length_mm)) : [];
  const edges = Number.isInteger(p.free_edges) ? p.free_edges : null;
  const lens = loops.map(l => mmText(l.length_mm) + ' mm').join(', ');
  const what = [edges === null ? '' : `${edges} free edge${edges === 1 ? '' : 's'}`, loops.length ? `${loops.length === 1 ? 'in 1 loop' : `in ${loops.length} loops`} (${lens})` : ''].filter(Boolean).join(' ');
  const whatKo = [edges === null ? '' : `자유 모서리 ${edges}개`, loops.length ? `고리 ${loops.length}개 ${loops.map(l => mmText(l.length_mm) + ' mm').join('·')}` : ''].filter(Boolean).join(', ');
  const gap = Number.isFinite(p.largest_gap_mm) ? mmText(p.largest_gap_mm) : null;
  const head = [`Open solid: the file gives a solid whose shell does not close${what ? `: ${what}` : ''}${gap ? `, the largest gap ${gap} mm` : ''}.`,
    `열린 솔리드: 파일이 준 솔리드의 셸이 닫히지 않습니다${whatKo || gap ? `(${[whatKo, gap ? `가장 큰 틈 ${gap} mm` : ''].filter(Boolean).join(', ')})` : ''}.`];
  const r = p.repairable_at_mm;
  if (Number.isFinite(r) && r > 0 && r <= REPAIR_GAP_LIMIT_MM)
    return [`${head[0]} Sewing at a gap of about ${mmText(r)} mm looks likely to close it (an estimate). If it does not close, the import is refused.`,
      `${head[1]} 꿰매기 틈 약 ${mmText(r)} mm로 닫힐 것으로 보입니다(추정). 닫히지 않으면 가져오기가 거부됩니다.`];
  if (Number.isFinite(r) && r > 0)
    return [`${head[0]} Sewing would need a gap of about ${mmText(r)} mm (an estimate), more than the ${REPAIR_GAP_LIMIT_MM} mm a repair sews. Fix the part in its CAD program.`,
      `${head[1]} 꿰매려면 틈이 약 ${mmText(r)} mm 필요해(추정) 수리가 꿰매는 ${REPAIR_GAP_LIMIT_MM} mm를 넘습니다. 원래 CAD 프로그램에서 부품을 고치세요.`];
  return [`${head[0]} Sewing cannot close it: its free edges do not pair up, as where a face is missing. Fix the part in its CAD program.`,
    `${head[1]} 꿰매서는 닫을 수 없습니다. 면이 빠진 경우처럼 자유 모서리가 짝을 이루지 않습니다. 원래 CAD 프로그램에서 부품을 고치세요.`];
}
