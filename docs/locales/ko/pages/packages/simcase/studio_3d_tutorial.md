# 튜토리얼: Studio에서 처음 만드는 3D 열 모델

[English](../../../../../packages/simcase/studio_3d_tutorial.md) | **한국어**

[문서 홈](../../index.md)

<!-- 1–7절의 *기울임* 구간은 모두 실행 중인 Studio의 인용입니다. 강조는 **굵게**만 씁니다.
tools/studio_browser/model3d_tutorial_browser.mjs가 단계를 수행하고, 인용이 보이지 않으면 그 문장을 짚으며 실패합니다.
이 한국어 페이지는 영어 페이지와 같은 구간을 같은 순서로 인용해야 합니다. -->

이 튜토리얼은 모델 작업 공간에 있는 Studio의 실험적 3D 카드 두 장, 즉 층 스택 속 구리 비아와 판을 관통하는 구리 비아를 차례로 다룹니다. 면과 그 이름을 찾고, 그 면에 온도를 고정하고, 정상 열을 풀고, 가장 뜨거운 점과 열 흐름률을 읽고, 매개변수를 바꿔 두 실행을 비교하고, 층을 잘라 단면을 내보내고, 너무 촘촘한 메시를 만나고, 원통을 영역의 옆면 너머로 옮기고, 프로젝트를 저장합니다. 단계 안의 *기울임* 글은 모두 Studio가 보이는 그대로입니다. `tools/studio_browser/model3d_tutorial_browser.mjs`가 브라우저에서 단계를 수행하며 하나하나 확인합니다.

메시에 따라 달라지는 수(가장 뜨거운 점, 열 흐름률, 노드와 사면체 개수, 단면의 범위)는 2026-11-29 meshloom 0.0.2(Linux)의 값입니다. 다른 meshloom은 다른 자릿수를 줄 수 있고, 그러면 스크립트가 그 문장과 두 값을 짚으며 이 페이지를 고칩니다. 나머지 수(열원, 부피, 추정, 제안 크기)는 메셔와 무관합니다.

## 0. 시작하기 전에

[작업 공간 빠른 시작](workspace_quickstart.md)대로 패키지를 설치하고 작업 공간을 시작하면 브라우저가 `http://127.0.0.1:8765/workspace`를 엽니다. 3D 메시에는 meshloom의 컴파일된 커널이 필요하며, 설치한 meshloom 휠에 들어 있습니다(소스 체크아웃에서는 [개발 안내서](../../development.md#환경)대로 빌드합니다). 3D 모델은 실험적이므로 페이지, 문구, 파일은 어느 릴리스에서든 바뀔 수 있습니다([3D 모델](workspace.md#3d-모델실험적)).

3D 편집기 상단의 언어 선택에서 **한국어** 또는 **English**를 고르세요. 편집 중에도 전환할 수 있습니다. 적층 비아 예제를 한국어 새 탭에서 바로 열려면 실행 중인 Studio 주소 뒤에 `/workspace?card=layer-stack-3d&fresh=1&lang=ko`를 붙이세요. 아래 단계에서는 영어 화면의 문구를 인용합니다.

## 1. 층 스택 카드를 열고 면 찾기

**Library**의 **3D models (experimental)** 아래 카드 *Via in a layer stack (3D heat)*에는 *Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)*라고 적혀 있습니다. 이 카드를 고르면 트리가 구성 요소를 *Component 1 · 3D · µm*, 매개변수를 *t_ox = 10 µm · via_w = 20 µm*, 층을 z 범위와 함께 *sub · 0–500 µm · oxide · 500–510 µm · top · 510–610 µm (covered in part by 2 (via))*로 보입니다.

트리에서 **Form result**를 고르면, 서버의 검사가 정확한 형상에서 *4 regions · 22 faces*를 만들었고 *Si (top) Si (top) · 4000000 µm³*처럼 영역마다 부피를 보입니다. 이 부피에 열원 밀도를 곱한 것이 카드의 4 W입니다.

보기나 **Faces** 목록(face 4)에서 비아의 윗면을 고릅니다. **Names** 상자는 *Face 4 · z = 510 µm*라고 읽고, 먼저 *Selects only this face:* 아래에 그 면만 고르는 이름 *via.z1*을, *Shared with other faces:* 아래에 비아 둘레 산화막 윗면에도 놓인 이름 *stack.oxide.top also selects face 3*을 보입니다. 모델 안쪽 면이므로 *Interior face: hide Si (top), the region above it, with Regions in the view toolbar to see it.*를 덧붙입니다.

## 2. 고른 면에 온도를 고정하고 실행하기

스택의 윗면(face 5, *Face 5 · z = 610 µm*)을 고릅니다. **Use for**에서 **Fixed temperature**를 고르면 이름 칸이 *Boundary name*이 되고 *z1*로 채워집니다: 이 면은 영역의 윗면이며, Studio는 카드가 아랫면에 이미 쓰는 z0과 같은 방식으로 이름을 붙입니다. **Names** 상자가 이 면에 보이는 두 이름 domain.z1과 stack.top.top도 모두 이 면만 고릅니다. **Temperature (K)**에 330을 넣고 **Apply**를 고르면 Messages가 *Fixed temperature 330 K on z1.*이라고 말하고, 트리의 Heat transfer (3D) 아래에 *Fixed temperature 2*, *z1 · 330 K*가 생깁니다.

**Study 1 · Steady**를 고르면 실행 전에 실행이 푸는 것을 보입니다: *Conditions: z0 at 300 K; z1 at 330 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.* **Run**을 고르면 Studio가 구성 요소를 메시하고 별도 프로세스에서 풉니다(*Meshing*, *Solving*, *Done*). 끝나면 Messages가 *Run 1 complete: maximum 363.756 K at the SiO2 / Si (top) interface. Its results belong to that run; editing the model does not change them.*라고 말하고, 도크 머리말은 *Run 1 · solved from the current model*로 읽힙니다.

실행 페이지가 값을 보입니다. *Temperature, max (whole model)*는 모델 전체에서 가장 뜨거운 점이며, 여기서는 산화막과 윗 실리콘이 나누는 노드입니다. *z0*을 지나는 열 흐름률은 *-0.317556 W*, *z1*은 *-3.68244 W*이고, 표 아래 줄이 그 부호를 알립니다: *Heat rate: positive into the model, negative out of it (a fixed temperature that removes heat shows a negative rate).* 두 값 모두 음수이므로 열은 두 고정 면으로 나가며, 합하면 열원이 넣는 4 W입니다. 메시 줄은 *Mesh: 1,551 nodes, 6,774 tetrahedra (meshloom). These are the current inputs.*입니다.

기본 메시는 10 µm 산화막을 거칠게 지나갑니다. 수렴한 독립 기준과 비교하면 카드의 기본 메시는 Tmax 상승을 8 %쯤 낮게 줍니다([3D 정상 열, 한계](thermal_steady3d.md)). Tmax는 첫 추정으로 읽고, 믿기 전에 Mesh 1을 세밀하게 하십시오. 2단계의 고정 온도를 주기 전, 출하한 그대로 돌리면 카드는 `W-HEAT-RESOLUTION`을 냅니다([메시 검사](thermal_steady3d.md#메시-검사)). 그 검사는 같은 메시의 2차 요소와 견주는데 그것도 그곳에서 조금 낮아, 수렴한 기준이 8 %인 곳을 약 6 %로 읽습니다. 그 기준에 견주면 비아에 4 µm 메시 제어를 둘 때 약 2 %, 8 µm일 때 약 4 % 안으로 들어오고, 둘 다 경고가 사라집니다. 이 튜토리얼의 실행에는 대신 먼저 답하는 `W-SOURCE-RESOLUTION`이 붙습니다.

## 3. t_ox를 바꾸고 다시 실행해 비교하기

**Parameters**를 골라 **t_ox**를 5 um으로 둡니다. 트리의 층은 *sub · 0–500 µm · oxide · 500–505 µm · top · 505–605 µm (covered in part by 2 (via))*가 되고, 도크 머리말은 이제 *Run 1 · the model changed since; press Run to update*로 읽힙니다. 같은 요소 크기에서 Mesh 1의 추정이 *size 40 µm · Estimate 25,000 tetrahedra · about 9 s*로 커집니다: 얇아진 산화막은 더 작은 요소로 메시됩니다.

**Run**을 다시 고르면 Messages가 *Run 2 complete: maximum 362.299 K in Si (top). Its results belong to that run; editing the model does not change them.*라고 말합니다. 가장 뜨거운 점은 이제 바깥 면이 아니라 윗 실리콘 안에 있고, 색 막대의 줄이 그렇게 말합니다: *Colours span the surface, 300–362.244 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.* 실행 페이지는 *Mesh: 3,899 nodes, 19,571 tetrahedra (meshloom). These are the current inputs.*로 읽히고 다른 실행의 메시를 말합니다: *Run 1 has a different mesh: 6,774 tetrahedra (this run 19,571).*

**Compare**를 엽니다. Run 1을 A, Run 2를 B로 보이고 먼저 *Different meshes (A: 6,774 tetrahedra, B: 19,571): the heat-rate rows compare runs on different meshes.*라고 말합니다. 표는 두 실행의 값마다 B − A를 보이고, *Inputs that differ*는 *Parameter t_ox: 10 µm → 5 µm*을 적습니다. 마지막 줄이 부호를 설명합니다: *Heat rates keep the run table's sign: positive into the model, negative out of it.*

## 4. 층 가운데를 잘라 단면 내보내기

Run 2의 결과를 보입니다. 보기 도구 막대의 **Section**과 **Apply** 옆에서 *Middle of a layer…*를 열고 *oxide (stack) · 500–505 µm*를 고르면, Studio가 단면을 산화막의 가운데인 z = *502.5*로 두고 적용합니다. 결과는 실행 장의 정확한 단면 *Cut z = 502.5 µm: 346.315–351.913 K.*를 보이고, 단면 범례 아래 줄은 *Colours use this cut's range, 346.315–351.913 K (5.6 K).*로 읽힙니다. 그 아래의 펼침 *Why steps show*가 단면에 보이는 작은 계단을 설명합니다.

**Apply** 옆의 **Cut (CSV)**(접근 가능한 이름은 *Cut (CSV) of the section shown*)를 고르면 Messages가 *Cut (CSV) saved as via-in-a-layer-stack-3d-heat-cut-z-502.5um.csv.*라고 말합니다. 파일은 *# cut plane: z = 502.5 um (0.0005025 m)*로 시작하고 열은 *x_m,y_m,z_m,temperature_K*입니다: 구성 요소의 길이 단위와 상관없이 좌표는 미터입니다.

## 5. 메시가 너무 촘촘할 때

**Mesh 1**을 골라 **Element size**를 2 um으로 둡니다. Studio는 메시를 시작하기 전에 추정하며, 이 메시는 한도를 넘습니다. Mesh 1 페이지는 *Mesh is not available: see Messages.*로 읽히고, Messages는 *Component 1 needs about 19,057,500 tetrahedra; the limit is 600,000. Element size 10.2 µm: under a minute (estimated about 45 s). Finest allowed: 6.38 µm, about 599,783 tetrahedra (estimated about 3 min).*라고 말합니다. 첫 크기는 1분 안에 메시되고, 둘째는 한도가 받는 가장 촘촘한 크기입니다. 크기마다 요소 크기를 그 값으로 두는 버튼 *Use 10.2 µm*와 *Use 6.38 µm*가 있습니다. 시간은 사면체 수에서 추정한 것이며, 느린 컴퓨터에서는 더 걸릴 수 있습니다.

거부의 **Details**는 *Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.*로 시작하고, 엔진의 코드와 추정 공식이 든 문장은 *For support* 아래에 있습니다. **Undo**를 골라 40 µm로 돌아갑니다.

## 6. 원통을 옆면 너머로 옮기기(구리 비아 카드)

**Library**로 돌아가 *Copper via through a slab (3D heat)*를 고릅니다. 프로젝트는 3D 모델을 하나만 담는데 이 프로젝트에는 실행 두 개와 함께 층 스택 모델이 있으므로, Studio가 먼저 묻습니다: *Open Copper via through a slab (3D heat)?*, 그리고 *This project holds Via in a layer stack (3D heat); a project holds one 3D model.*와 *Replacing drops Via in a layer stack (3D heat) from this project: its document and its 2 runs.* 버튼은 *Save and replace*, *Replace without saving*, *Open in a new tab*, *Cancel*입니다. *Open in a new tab*을 고르면 층 스택 모델은 이 탭에 남고, 새 탭은 구리 비아 카드로 자기 프로젝트를 시작합니다. 새 탭은 *This tab was opened for one 3D model: it offers no browser recovery and keeps none. Use File › Save for a file you can keep.*라고 말합니다.

이 카드는 미터 단위(*Component 1 · 3D · m*)이며 원통이 하나 있습니다(*r 0.3 m · z 0–1 m*). 트리에서 *1 Cylinder via*를 골라 **cx**를 0.8로 두면, 원통이 영역의 옆면 x = 1 m을 가로지르는데 빌더는 이것을 받지 않습니다. Messages는 *Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element size (0.1 m) to the side; r = 0.19 m forms.*라고 말합니다. 이름 붙은 값마다 *Use cx = 0.6 m* 같은 버튼이 있으며, Studio는 검사가 그 값으로 형상을 만들고 메시를 추정한 뒤에만 값을 말합니다. **Details**는 *Cylinder via in Component 1 crosses the domain side x = 1 m.*로 시작하고, 엔진의 코드와 문장은 *For support* 아래에 있습니다.

*Use cx = 0.6 m*를 고르면 cx가 *0.6*이 되고 거부가 사라집니다. 이 탭을 닫습니다.

## 7. 프로젝트 저장과 파일에 담기는 것

첫 탭으로 돌아가 **File › Save**를 고릅니다. 아직 고른 파일이 없으므로 Studio가 이름을 묻고 파일에 담길 것을 말합니다: *The file will hold Via in a layer stack (3D heat) (2 runs).* **Download**를 고르면 Messages가 *Project file untitled-project.json sent to your browser's Downloads: Via in a layer stack (3D heat) (2 runs).*라고 말합니다.

프로젝트 파일은 *"format": "openphysics-studio-project"*와 *"version": 2*인 JSON입니다. 모델 항목은 *"kind": "model3d"*이고, 그 세션(*"application": "model3d"*)이 문서와 *2 runs*, 즉 실행마다 값과 면 지도가 든 기록을 담습니다. 메시와 보기는 담지 않습니다: 파일을 연 뒤 Mesh 1은 다시 메시하고, 실행의 단면과 탐침에는 실행을 다시 계산해야 합니다([프로젝트 파일](workspace.md#프로젝트-파일)).

## 8. 만나게 되는 한계

- 프로젝트는 3D 모델을 하나만 담습니다(6단계). 다른 3D 카드는 새 탭에서 열거나 바꿉니다.
- 기본 메시의 Tmax 상승은 독립 scikit-fem P2 기준보다 8 %쯤 낮습니다([3D 정상 열](thermal_steady3d.md)). Tmax를 믿기 전에 Mesh 1을 세밀하게 하십시오(2단계).
- 단면과 면 CSV 파일은 미터 단위입니다(4단계).
- 메시 추정과 그 시간은 잰 값이 아니라 상한입니다(5단계).
- 메시, 단면, 보기는 저장되지 않고 실행은 저장됩니다(7단계). 브라우저 복구는 3D 모델의 마지막 사본을 보관합니다(Library › Continue where you left off, 또는 Workspace tools › Restore 3D model from this browser).

## 빈 모델에서 입체 그리기

모델 라이브러리나 3D 작업 공간에서 **새 빈 3D 모델**을 누르면 새 탭에 mm 단위의 XY 스케치가 열립니다. 격자에 직선 윤곽의 꼭짓점을 차례로 찍고 첫 점을 다시 클릭하거나 **윤곽 닫기**를 누르세요. 오목한 윤곽도 그릴 수 있습니다. **스케치 평면 Z**와 **돌출 높이**를 입력하고 **돌출하기**를 누르세요. 높이가 음수이면 아래로 돌출합니다.

돌출 직후에는 **면 밀기·당기기**가 켜집니다. 윗면과 아랫면을 끌면 높이가 바뀌고, 옆면을 끌면 해당 윤곽선이 평행하게 이동합니다. 선으로 표시되는 미리보기를 보고 마우스를 놓아 적용하거나, 끄는 중에 Esc를 눌러 취소하세요. 빈 곳을 끌면 모델을 돌려 아랫면도 볼 수 있습니다. **실행 취소**는 한 번의 면 편집을 되돌립니다. **XY 평면에 스케치**를 누르면 다른 높이에서도 두 번째 입체를 그릴 수 있습니다. 더 큰 입체가 필요하면 모델 트리에서 **해석 영역**을 먼저 넓히세요.

그린 입체는 프로젝트 파일에 다각형 돌출 형상으로 저장됩니다. **메시**를 누르면 사면체 메시를 생성합니다. 정상상태 열해석은 바깥 면을 선택해 고정 온도를 지정하고 **실행**을 누르세요.

## 면에 스케치하고 포켓 파기(CAD 버전 5)

상태: 이 단계는 CAD 버전 5를 읽는 Studio가 있어야 합니다([버전 5 계약](cad_document_v5.md)을 구현하는 중입니다). 버전 4 문서에서는 **치수 스케치** 카드를 쓰세요.

1. 버전 5 CAD 문서에서 **새 스케치**를 누르고 평면 `XY`를 고른 뒤 **평면에 스케치**를 누르세요. 스케처가 열리고 *sketch x → +X, sketch y → +Y, normal +Z*라고 알려 줍니다.
2. **선**으로 직사각형의 네 변을 그리세요. 각 변을 앞 변의 끝점에서 시작하면 그 점에 맞춰지며 `coincident` 구속이 생깁니다. 변을 수평이나 수직에 가깝게 그리면 그 구속이 붙습니다. 첫 꼭짓점에 `origin` 구속을, 아래 변에 `length` 40, 오른쪽 변에 20을 더하세요. 진단 줄에 *완전히 구속되었습니다*가 나옵니다.
3. 스케치 아래 **형상 추가** → `extrude`, 연산 `new`, 깊이 10을 고르세요. 면 6개, 부피 8,000 mm³인 입체가 됩니다.
4. **면에 스케치**를 누르고 윗면을 클릭하세요. 그 위에 10 × 6 직사각형을 그리고 `coordinate` 구속 두 개로 (15, 7)에 고정한 뒤 길이 두 개를 주세요. 연산 `cut`, 판의 바디, 깊이 4, **반대 방향**을 켠 `extrude`를 더하면 240 mm³의 포켓이 파여 7,760 mm³가 남습니다.
5. **면 밀기/당기기**를 켜고 포켓 바닥을 2 mm 아래로 끄세요. 빼기 깊이가 6이 되고 부피는 7,640 mm³입니다. **실행 취소** 한 번으로 되돌립니다.
6. 판의 아랫면에도 스케치해 보세요. 아랫면은 아래를 향하므로 스케치 y가 첫 스케치와 반대인 −Y 방향이라고 스케처가 알려 줍니다.
