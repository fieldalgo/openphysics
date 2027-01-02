# 실험적 모델 작업공간

[English](../../../../../packages/simcase/workspace.md) | **한국어**

`openphysics`(배포판 `openphysics`와 함께 설치됨)를 실행하거나, 선택 의존성 `simcase[studio]`를
설치한 뒤 `simcase-studio --workspace`를 실행하면 이 작업공간이 브라우저에 바로 열립니다. 포트는 `simcase-studio --workspace --port 8770`으로
지정하며, `--no-browser`를 추가하면 브라우저를 열지 않고 주소만 출력합니다. 스레드 수를 정하지 않으면
Studio는 [BLAS 스레드 하나](../../guide/execution-paths.md#blas-스레드-수)로 풉니다.
기존 첫 화면의 **Open experimental model workspace**를 누르거나 같은 서버의
`/workspace`를 직접 열어도 됩니다. 기존 광학·열 편집기는 `/`에 있으며, 거기서 **Open…**으로
고른 다른 종류의 문서는 이 작업공간으로 넘어옵니다.
별도 프록시, JavaScript 빌드, CDN 또는 새 의존성은 필요하지 않습니다.

처음이면 [빠른 시작](workspace_quickstart.md)부터 따라 하세요. 빌드 검토와 첫 사용자 점검에는 [수용 점검표](workspace_acceptance.md)를 사용하세요.

## 작업 공간 배치와 시각 기반

맨 위 페이지 탭 **Library**, **Model**, **Connections**, **Results**, **Compare**는 탭 목록입니다. 보이는
페이지의 탭이 선택되어 Tab 정지점 하나가 되고, 왼쪽·오른쪽 화살표와 Home, End는 다른 탭으로 옮겨 그 페이지를 엽니다.
그 아래 페이지는 모든 탭이 제어하는 탭 패널(`role=tabpanel`)이며 고른 탭의 이름을 따릅니다.
작업대는 상단 명령 리본, 왼쪽 모델 트리와 인접한 Settings, 오른쪽의 넓은
Graphics, 하단 Study/Messages 영역으로 구성됩니다. 리본은 Project, Edit,
Model setup, Physics, Compute로 묶습니다. **Geometry**, **Materials**, **Mesh**, **Study**는
모델 트리와 같은 설정을 엽니다. **Physics → Installed**는 [설치된 물리](#설치된-물리)를 엽니다.
Compute에는 고른 애플리케이션의 실행 명령이 있으며, 모든 모델(광학, 정상 열, 줄 가열, 다중물리)에서
이름은 **Run study**입니다(모델 이름은 헤더에 나옴). 광학 작업 순서는 모델을 가리지 않는 별도 줄에 표시합니다.
하단 영역은 해석 순서와 Messages를 보여 주며, Joule 가열을 실행한 뒤 Results에서는
**Solver log**가 함께 나옵니다.

리본 왼쪽의 **File** 메뉴로 파일을 열고 저장하며, **Edit**에는 **Reset design**이 있습니다. 리본의
**Open…**과 **Save** 버튼은 **File › Open…**과 **File › Save**의 바로 가기입니다
([File 메뉴와 파일 종류](#file-메뉴와-파일-종류)). Save는 모든 모델(광학, 열, Joule 가열, 다중물리)에서
완료된 광학 실행과 비교를 포함한 세션 전체, 또는 실행을 포함한 다중물리 모델을 저장합니다.
**File › Export › Model file…**은 입력만 저장하고, **File › Browser copy**에 브라우저 초안이 있습니다. 하단 상태줄의
**Workspace tools**에서 연결, 복구, Reset layout에 접근하고, 그 옆에 **Installed physics**가 있습니다.
둘 다 상태줄 위로 열리며 한 번에 하나만 열리고, Escape로 열린 것을 닫습니다. Library를
포함한 모든 페이지에서 쓸 수 있습니다. 1000 px보다 좁으면 Compute 명령이 보이도록 리본에서
Physics 묶음을 뺍니다. Installed physics는 상태줄에 그대로 있습니다. 열 결과와 Joule 가열 결과는 현재 탭에만 남습니다.

넓은 화면에서 Settings와 Graphics는 독립적으로 스크롤됩니다. 모델 트리/Settings의
기본 폭은 240/320 px이며 기존 저장 폭을 유지합니다. 두 구분선 모두 오른쪽으로
끌면 해당 패널이 넓어집니다. 구분선에 포커스하고 좌우 화살표를 사용할 수 있으며
Shift는 큰 간격, Home/End는 최소/최대 폭입니다. 좁은 창에서는 트리·설정이
Graphics 위로 이동하고 휴대전화에서는 세로로 쌓입니다. 위치·크기 입력은 두 열로 묶습니다.

로컬 CSS는 밝은 중립색, 파란 선택 표시, 시스템 글꼴과 작은 사각형 조작부를
사용합니다. 기본 글자·입력 라벨은 13 px, 제목은 18–20 px, 숫자 입력 높이는 32 px입니다.
리본·상태 보조 문구는 별도 크기입니다. 토큰은 `workspace.css` 상단에 있습니다.
포커스 표시, 건너뛰기 링크, 텍스트 상태, 기본 폼 컨트롤을 유지합니다. 화면 틀과
선 아이콘은 직접 작성했으며 새 런타임 의존성, 글꼴 다운로드, CDN은 없습니다.

**Connections**는 이름 있는 포트와 곡선 연결선으로 단방향 설정을 보여 줍니다.
노드·포트·트리의 물리 항목을 선택하면 설정을 엽니다. 열원은 분홍색, 온도는
주황색, 형상 갱신은 보라색 점선입니다. 제외한 물리에 의존하는 선은 사라지고
패널 폭이 바뀌면 포트 위치를 따라갑니다. 작은 화면에서는 그래프를 가로로 스크롤합니다.
포트는 설정 확인용이며 임의 배선, 장 전달, 연성 실행은 미지원입니다.
광학·열 단일 물리 계산의 기존 솔버 계약은 유지합니다. Joule 가열 애플리케이션에서는
하나의 해석이 함께 푸는 두 인터페이스, Electric currents와 Heat transfer를 보여 줍니다(배지에
`joule.steady2d` 또는 `joule.temperature2d` 표시). 분홍색 Joule heat → heat source 선이 있고,
사용하는 재료에 σ(T)가 있으면 노드 아래로 돌아가는 주황색 온도 → 전도율 선이 더해집니다.
인터페이스 체크 상자는 없으며 선을 다시 연결할 수 없습니다.

## File 메뉴와 파일 종류

리본 왼쪽의 **File** 메뉴는 메뉴 버튼입니다. Enter, Space, Down은 첫 항목에서 메뉴를 열고, Up과 Down은
항목을 옮기며, Right는 하위 메뉴(또는 다음 메뉴)를 열고, Left는 하위 메뉴를 닫거나(또는 이전 메뉴를 열고),
Escape는 한 단계를 닫고 초점을 돌려주며, Tab은 메뉴를 모두 닫습니다. 단축키는 항목 옆에 보입니다.

| 항목 | 단축키 | 하는 일 |
|---|---|---|
| **Open…** | Ctrl+O (⌘O) | 프로젝트 파일, 또는 어느 모델의 세션 파일이나 모델 파일을 엽니다. 리본의 **Open…**(round 17부터 접근성 이름이 보이는 글자 그대로 *Open…*입니다. 전에는 *Open*)과 Library의 **Open file…**도 같습니다. 물리 항목이 하나인 JSON 문서(`simcase run`이 읽는 파일)는 그 종류를 실행하는 화면(3D 모델, Transient magnetics, Plates and shells, 2D physics, 3D frames, Particles and rays)에서 열립니다. 그 네 전용 화면이 저장한 세션 파일은 화면 자체의 Open session처럼 그 화면에서 실행과 함께 열립니다. 그 밖의 문서는 다중 물리 화면에서 열리고, 이 작업 공간이 실행하지 않는 종류면 Run이 꺼진 채 그렇다고 알립니다. |
| **Save** | Ctrl+S (⌘S) | [프로젝트 파일](#프로젝트-파일)을 저장합니다: 탭의 모든 모델과 실행. 브라우저의 저장 대화상자로 Save As를 한 뒤에는 묻지 않고 그 파일에 다시 씁니다. Studio가 대신 내려받는 경우에는 프로젝트 파일 이름(Save As나 Save에서 고른 이름, 또는 연 프로젝트 파일)으로 내려받으며, 이 탭이 이미 내려받은 파일이면 먼저 **Download again**, **Save As…**, **Cancel** 중에서 묻습니다(round 25). 프로젝트 파일이 없으면 Save As처럼 묻습니다. 리본의 **Save**와 같습니다. |
| **Save As…** | Shift+Ctrl+S (⇧⌘S) | 고른 이름으로 프로젝트 파일을 저장합니다. 프로젝트 파일 이름, 없으면 프로젝트 이름을 딴 이름(이름 없는 프로젝트는 `untitled-project.json`)으로 시작합니다. |
| **Export › Model file…** | | 보이는 모델의 모델 파일(입력만)을 모델 이름으로 내려받습니다. 예: `optical-waveguide.json`. |
| **Export › Model with runs (session file)…** | | 보이는 모델과 그 실행을 이전 Studio도 여는 세션 파일로 저장합니다. 늘 이름을 묻습니다. |
| **Browser copy › Save browser draft**, **Restore browser draft** | | 광학 입력을 이 브라우저에만 보관하거나 되돌립니다. |
| **Edit › Reset design** | | 모델을 기본 설계로 되돌립니다. |

파일 종류마다 담는 것:

| 종류 | 담는 것 | 이름 | 만드는 명령 |
|---|---|---|---|
| 프로젝트 파일 | 탭의 모든 모델을 각각 세션 파일로 한 파일에(버전 1, [3D 모델](#3d-모델실험적)이 있으면 버전 2, 3D 구성 요소가 둘에서 넷이면 버전 3, [프로젝트 파일](#프로젝트-파일)). | Save As에서 고른 이름, 이름 없는 프로젝트에는 `untitled-project.json` 제안 | **File › Save**, **Save As…** |
| 세션 파일 | 한 모델의 입력과 완료한 실행, 실행 이름과 고정, 비교(광학: 버전 7, 9–14, 16 가운데 담은 내용을 담는 가장 낮은 버전, 예를 들어 [열린 경계](#광학-작업-공간의-열린-경계)가 있으면 10, 실행이 6개를 넘으면 13, 필드가 단정밀도이면 [14](#광학-세션-파일버전-14), 실행 시각이 있으면 [16](#광학-세션-파일버전-16)), 정상 열과 Joule 가열의 입력, 또는 실행과 히터 없는 결과를 포함한 다중물리 모델(버전 8, 실행이 6개를 넘으면 [15](#다중물리-모델의-세션-파일버전-15), 압축 맵이 있으면 [17](#다중물리-모델의-세션-파일버전-17)). File › Open은 광학 버전 6도 읽습니다. | `<model>-session-YYYY-MM-DD-HHMM.json`, 또는 고른 이름(CAD 모델: 이름의 영문 소문자와 숫자, 남는 글자가 없으면 `cad-sketch`) | **File › Export › Model with runs (session file)…**, **Results › Export this run** |
| 모델 파일 | 모델 입력만: 실행도 계산 결과도 없음(광학, 정상 열, Joule 가열 입력, 버전 7 또는 8, 열린 경계가 있으면 9, 또는 다중물리 문서). | 모델 이름. 예: `optical-waveguide.json`, `heat-conduction.json`, `joule-heating.json`, `heated-silicon-waveguide.json` | **File › Export › Model file…** |
| 브라우저 초안 | 광학 입력, 이 브라우저에만(파일 아님). | — | **File › Browser copy › Save browser draft** |
| 브라우저 복구 | 완료한 실행이 있는 최근 세션, 이 브라우저에만(파일 아님). | — | 자동([노트북 자동 복구](#노트북-자동-복구)) |

과도 자기, 판·쉘, 2D 물리, 3D 골조는 따로 된 화면이고, 그 문서는 프로젝트 파일에 들지 않습니다. 이런 화면에 문서가 보이는
동안 **File › Save**, **Save As…**, **Export › Model with runs**는 그 화면의 세션 파일을 씁니다(화면의 **Save session**과
같고, 이름은 묻지 않습니다). **Export › Model file…**은 그 문서를 씁니다. 저장과 **Run**처럼 여기서도
친 뒤 적용하지 않은 값을 먼저 적용합니다. **Particles and rays**에는 세션 파일이
없습니다. 거기서는 저장이 그렇다고 말하고, **Export › Model file…**이 문서를 씁니다.
친 값은 다른 탭이나 모델 고르기 화면(Library)을 보는 동안에도 남습니다. 파일로 저장하지
않은 값, 고침, 실행이 있으면 같은 화면에서 다른 문서를 열 때와 브라우저 탭을 새로 고치거나 닫을 때 먼저 묻습니다. 거부된 값이
있는 문서도 저장은 하지만, 그대로는 실행되지 않는다고 말합니다.

같은 모델과 실행이면 세션 파일과 모델 파일은 프로젝트 파일 이전에 Studio가 쓰던 것과 바이트까지 같습니다.
Messages는 입력만 담은 파일을 *model file*, 한 모델과 그 실행을 *session file*, 탭 전체의 파일을 *project
file*이라고 부르며, 화면의 "project"는 그 파일만 뜻합니다.

**Save As가 저장하는 곳.** 브라우저에 웹 페이지용 저장 대화상자(`showSaveFilePicker`, 보안
컨텍스트에서만: `http://127.0.0.1`과 `http://localhost` 포함)가 있으면 Save As는 사용자의 클릭이나 키
입력에서 바로 그 대화상자를 열고, 제안 이름(현재 파일이 있으면 그 이름)과 JSON 파일 형식 하나를 넘긴 뒤
고른 파일에 씁니다. 대화상자는 브라우저가 Studio에 마지막으로 쓴 폴더(대화상자 `id` `openphysics-project`)에서,
파일을 고른 뒤에는 현재 파일의 폴더에서 열립니다(`startIn`은 그때만 넘김). Studio는 쓴 파일을 기억하므로 파일이 프로젝트를 대신할 때까지 **Save**는 대화상자 없이 그 파일에
다시 씁니다. Chromium은 기억한 파일을
쓰기가 끝나야 바꾸므로 Save의 쓰기가 실패하면 파일은 그대로이고 *Project not saved: … could not be written
(…); the file is unchanged.*가 나옵니다. 대화상자에서 방금 고른 파일은 브라우저가 이미 만들거나 비웠을 수
있으므로 첫 쓰기가 실패하면 *…; the browser may have left it empty.*가 나옵니다. 대화상자를 닫으면 *Save As
cancelled; nothing was written.*(Save가 열었으면 *Save cancelled; …*), 쓰기 뒤에는 *Saved to <name>*이 나옵니다. 그 밖의 경우(Firefox, Safari, 보안 컨텍스트가 아닌
페이지)나 저장 대화상자를 쓸 수 없을 때(예: 이를 막는 관리형 브라우저) Studio는 자체 대화상자에서
**File name**을 묻습니다. 영문(ASCII) 글자, 숫자, 공백과 `.`, `_`, `-`, `(`, `)`만 받고(다른 문자, 예를 들어
한글은 지워짐), `.json`이 없으면 붙입니다.
브라우저가 Downloads 폴더에 저장하거나, 그렇게 설정했다면 위치를 묻는다고 안내하고, (Save As로 열었을 때는)
*This browser cannot write to the file, so later saves download again under this name and may add “ (1)”.*라고
알립니다(이 브라우저는 파일에 쓸 수 없어 이후 저장도 이 이름으로 다시 내려받고 “ (1)”이 붙을 수 있음). 저장
대화상자가 동작하는 Chrome과 Edge는 이 대화상자를 보이지 않고 같은 파일에 씁니다. 저장 대화상자가
없는 브라우저는 파일을 덮어쓸 수 없어 저장할 때마다 새 다운로드로 남깁니다. **Download**는 파일을
브라우저에 넘깁니다. 그러면 Messages에 *Session file <name> sent to your browser's Downloads*가 나옵니다.
**Save**로 연 대화상자는 Downloads 폴더에 같은 이름의 파일이 있으면 브라우저가 “ (1)”을 붙일 수 있다고도 알립니다.
Studio는 다운로드가 보관됐는지 알 수 없습니다. Studio는 그 이름을 **File › Open…**으로 연 프로젝트 파일의
이름처럼 프로젝트의 파일로 기억합니다. 그러면 **Save**(와 Ctrl+S)는 그 이름으로 내려받고, Save As도 그 이름으로
시작합니다. 열거나 복원한 파일은 첫 Save가 묻지 않고 내려받습니다. 이 탭이 그 파일을 한 번 내려받은 뒤에는, 다운로드는 그 파일을
바꿀 수 없으므로 Save가 먼저 묻습니다(round 25, A2): *Download design-a-ng.json again? This browser cannot replace the earlier
file and may name the new one design-a-ng (1).json.*와 **Download again**(*Downloaded <name> again: … A download cannot replace the
earlier file, so your browser may add a number such as “ (1)” to its name.*; round 18: 전에는 (1) 사본이 이미 있어도
*<name> (1).json*이라 했음), **Save As…**(그 이름을 채운 이름 대화상자), **Cancel**(*Save cancelled; nothing was written.*).
**Download again** 뒤에는 다음 Save As나 Open까지 헤더가 그 시각과 브라우저가 붙였을 수 있는 이름을 밝힙니다(round 26, C3):
*design-a-ng · design-a-ng.json · downloaded again 11:45 AM (your browser may have named it design-a-ng (1).json)*, 바꾼
뒤에는 *… · changed since downloaded again 11:45 AM (…) · …*. round 29(L3)부터 번호는 이 탭에서 그 이름으로 한 Download again의 횟수입니다: 두 번째는 *(your browser may have named it design-a-ng (2).json)*이고 그다음도 마찬가지이며, Save As나 Open 뒤에는 다시 셉니다. Download again 전의 질문도 같은 번호를 밝힙니다(*… may name the new one design-a-ng (2).json.*).
파일이 없는 프로젝트의 첫 Save는 이름 대화상자를 그대로 쓰고, 브라우저의 저장 대화상자(Chrome, Edge)는 바뀌지 않습니다. 프로젝트를 저장할 때마다 이름 대화상자는 파일에 담길 모델과 각 모델의 실행 수도 밝힙니다: *The file will hold
Optical waveguide (2 runs) and Heated silicon waveguide (1 run).*(round 18; 열 전도나 Joule 가열 모델은 *(no runs)*). 그 파일을 쓰거나 연 뒤로 프로젝트의 모델이 바뀌었으면(광학
모델을 저장한 뒤 가열 모델을 더한 경우처럼) **Save**는 대신 그 이름을 채운 Save As 이름 대화상자를 열고 까닭을 밝힙니다: *This
project now holds Optical waveguide and Heated silicon waveguide; study.json holds Optical waveguide. Save under
this name or another.*(round 17). 저장 선택 창에서 기억한 파일은 전처럼 씁니다. 파일이 프로젝트를 대신하면 저장 대화상자에서 기억한
파일처럼 이 이름도 버립니다. 모델을 바꾸거나 **Reset design**을 해도 같은 프로젝트이므로 이름은 남습니다.
**Export › Model with runs (session file)…**은 각 모델의 세션 파일 이름(연 세션 파일, 또는 거기서 고른 이름)에
같은 규칙을 쓰고 늘 묻습니다. **Export › Model file…**은 늘 내려받습니다.

저장 대화상자(`window.showSaveFilePicker`)의 브라우저 지원. 2026-11-23에
[MDN browser-compat-data](https://github.com/mdn/browser-compat-data) 8.1.10(2026-11-19 데이터,
[MDN 문서](https://developer.mozilla.org/en-US/docs/Web/API/Window/showSaveFilePicker))과
[Chrome File System Access 문서](https://developer.chrome.com/docs/capabilities/web-apis/file-system-access)에서 확인했습니다.

| 브라우저 | 저장 대화상자(`showSaveFilePicker`) | Studio의 Save As |
|---|---|---|
| Chrome, Edge(데스크톱) | 86부터 지원 | 브라우저의 저장 대화상자, Save는 같은 파일에 다시 씀 |
| Opera(데스크톱) | 72부터 지원 | 브라우저의 저장 대화상자 |
| Android용 Chrome | 132부터 지원 | 브라우저의 저장 대화상자 |
| Firefox(데스크톱, Android) | 미지원 | Studio의 이름 대화상자, 그다음 다운로드 |
| Safari(macOS, iOS) | 미지원 | Studio의 이름 대화상자, 그다음 다운로드 |

자동화되거나 헤드리스인 브라우저(`navigator.webdriver`)는 저장 대화상자를 보여 줄 수 없으므로 Studio가 입력한
이름으로 파일을 내려받습니다. 이 데이터에서 API는 실험적(experimental)으로 표시됩니다. 자동 점검은 데스크톱 Chrome의 실제 대화상자를
조작하지 않고 `showSaveFilePicker`를 그 경계에서 바꿔 넣습니다([개발 안내](../../development.md) 참고).

## 프로젝트 파일

**프로젝트 파일**은 Studio 탭의 모든 모델을 담으므로, 파일 하나로 광 도파로와 가열 실리콘 도파로를 실행과
함께 되돌립니다. **File › Save**와 **Save As…**가 쓰고 **File › Open…**이 읽습니다. 프로젝트에는 작업 공간
모델(광학, 정상 열 또는 Joule 가열 입력과 광학 실행)이 그 카드를 고르거나 작업 공간 파일을 연 때부터, 다중물리
모델이 그것을 연 때부터, [3D 모델](#3d-모델실험적)이 그 카드를 고르거나 그 세션 파일을 연 때부터 들어갑니다.

**탭의 프로젝트.** 제목 표시줄은 저장 표시의 말로 프로젝트와 그 파일을 알립니다.

- 브라우저의 저장 대화상자가 쓴 뒤: *Heater study · heater-study.json · saved 13:15*
- 내려받은 뒤: *Heater study · heater-study.json · downloaded 13:15*, 제목 텍스트는 *Your browser may have
  added “ (1)” to the file name.*
- File › Open 뒤: *Heater study · heater-study.json · opened*
- 모델이 바뀐 뒤: *Heater study · heater-study.json · changed since saved 13:15 · kept for recovery in this
  browser*
- 처음 저장하기 전: *Untitled project · not saved to a file · kept for recovery in this browser*
- File › Open으로 세션·모델 파일(`run-a.json`)을 열어 만든 프로젝트가 바뀐 뒤: *Untitled project · changed since run-a.json,
  not saved · kept for recovery in this browser*(round 24, B2: 전에는 상태 표시줄의 *Changed since
  session file run-a.json* 옆에서 *not saved to a file*였음). 막 연 때는 여전히 *not saved to a file*이고, 사본의 이름 없는
  복구 기록도 바뀐 뒤 같은 말을 합니다. 어떤 파일도 없었던 프로젝트만 변경 뒤에도 *not saved to a file*입니다.

"Changed"는 모든 모델의 입력, study 설정, 실행, 이름, 고정, 비교와 프로젝트 이름을 셉니다. 페이지, 보기,
선택한 실행은 바뀜이 아닙니다. 바닥줄은 전처럼 보이는 모델의 저장 표시를 보여 줍니다. Library도 제목 줄에
같은 줄을 보여 주고, **Rename**이 붙은 **Project name** 칸은 **Open file…** 줄 오른쪽에 있습니다(한 줄이라 카드와
복원 제안이 첫 화면에 남음). 이름은 앞뒤 공백을 뺀 1–80자이고 제어 문자는 받지
않습니다. 빈 이름은 이유를 말하며 거부하고 칸은 남은 이름을 보여 줍니다. 바꾼 이름은 다음 File › Save에
쓰입니다. 이름 없는 프로젝트는 처음 저장할 때 고른 파일 이름에서 `.json`을 뺀 이름을 받습니다
(`design-a-ng.json`이면 *design-a-ng*). 파일 이름에서 온 이름은 파일을 따라갑니다: `design-b.json`으로 Save As하면
프로젝트 이름이 *design-b*가 되고, 헤더와 Open 알림도 그 이름을 씁니다. **Rename**으로 정한 이름은 Save As가 다른
파일 이름을 써도 유지됩니다. 연 프로젝트 파일의 이름이 파일 이름에서 `.json`을 뺀 것과 같으면 파일에서 온 이름으로,
그 밖의 이름은 Rename으로 정한 이름으로 봅니다. 파일 형식(`name`)은 바뀌지 않습니다.

**모델 바꾸기.** 다른 카드를 골라도 모든 모델은 탭에 남습니다. 프로젝트에 있지만 보이지 않는 모델의 카드에는
*In this project · N runs*가 나오고, 고르면 그 모델이 실행과 자체 Undo까지 두고 간 그대로 보입니다. 전용 화면의
카드(Transient magnetics, Plates and shells, 2D physics, 3D frames)도 같습니다. 문서를 가진 화면은 다시 고르면 두고 간
그대로 보이고("2D physics shown as it was left. Nothing was computed."), 문서가 없는 화면만 첫 예제를 엽니다. 아무것도
묻지 않습니다. 떠나기 질문은 파일이 프로젝트를 대신할 때만 나옵니다: *Replace Heater study? Optical waveguide (2
runs) and Heated silicon waveguide (1 run) have runs in no file. Save project first to keep them.*, 단추는
**Cancel**, **Save project, then open**, **Open without saving**.

**보이는 것이 쓰이는 것.** 2D physics, Plates and shells, Transient magnetics, 3D frames의 필드에서 적고 적용하지 않은 값의
규칙은 이것 하나입니다. 이 화면들에서는 값을 그 양식의 **Apply**(또는 필드에서 Enter)가 문서에 씁니다.
- **Run, Save session, Save document**(문서 내보내기)는 적고 적용하지 않은 값을 모두, 각자 자기 양식의 Apply로 먼저
  적용합니다. 보이는 설정과, 적은 글을 남기고 떠난 트리의 모든 행이 해당합니다. Messages가 그렇게 적고(*Applied first: …*),
  마지막 메시지에도 남습니다(*Run 2 complete … Applied first: …*).
- **거부된 값은 동작을 멈춥니다.** 그 필드를 이름으로 말하고 그 행을 보이며 글은 필드에 남습니다: *Not run: … holds a value
  that is not applied and is refused: …* 또는 *Not saved: … Nothing was written.*
- **행을 바꿔도 글은 남습니다.** 한 행에 적고 다른 행으로 가면 글을 남겨 두고, 트리의 그 행에 표시하며(✎, *적고 적용하지
  않음*), 그 행을 다시 보이면 되돌려 놓습니다. 그 사이 단위 메뉴가 값을 다른 단위로 바꿔 썼어도 그렇습니다. 다음 Run, Save,
  Export가 적용합니다. 글은 양식마다 남기므로, 여러 행에 보이는 양식(Section과 각 Ply 행의 플라이)은 어느 행에서나 가장
  나중 글을 보입니다. 적용하면 그 글이 값이 되어 표시가 사라지고, 그 뒤의 Undo를 다음 Run이 되돌리지 않습니다.
- **다시 그려도 글은 남습니다**(실행이 끝나거나 확인이 답할 때). 그 필드가 같은 값을 가지는 한입니다. 적고 있던 필드는 초점과
  커서 위치를 지킵니다.
- **"추가" 양식은 모델의 값이 아닙니다**(집중력, 경계의 음향 조건, 골조의 절점이나 부재). Run, Save, Export는 그것을 더하지
  않으며, 반쯤 채운 것도 아무것도 멈추지 않습니다.
- 적층판의 플라이마다 Apply가 있는 양식 하나입니다. 플라이를 옮기거나 더하거나 지우기 전에 그 플라이에 적은 글을 먼저 적용하므로,
  글은 그 플라이를 따라갑니다.
- 단위 메뉴는 바꾸는 즉시 씁니다. 그것이 보이는 것은 적은 글이 아닙니다.
- 2D physics에서는 적고 적용하지 않은 글 위에 다른 모델을 열 때도, 고친 것이나 실행이 있을 때처럼 먼저 묻습니다.

다른 문서를 열면 아무것도 쓰지 않습니다. 고친 것이나 실행을 바꿀 때는 먼저 묻습니다(아래). 3D 모델 화면은 그런 글을
적용하지 않고 이름을 알려 줍니다(다음 문단). 앱 자체의 프로젝트 Save는 이 화면들을 담지 않습니다. 단 3D
frames는 그 Save가 Save session입니다. 이 규칙 전에는 Run이 옛 값을 쓰고 *Run 1 matches the model*이라고 했습니다. 2D physics와 3D frames에서는 연 뒤에 고쳤거나 실행이 있는 모델
위에 다른 예제, 문제 유형, 문서, 세션을 열면 먼저 묻습니다(*Opening another model replaces …. Open it?*). Cancel은 그대로
둡니다. OK 뒤에는 바뀐 모델을 문서와 실행째 남겨 두고 **<제목> 되살리기**를 보입니다. 누르면 그대로 돌아옵니다. 여전히 고친
것으로 세고, 실행은 같은 번호입니다. 보이던 모델은 다시 묻고 같은 식으로 남겨 둡니다. 마지막으로 바뀐 모델 하나만 남기며,
보이는 모델을 고치면 버립니다.
`tools/studio_browser/replace_undo_browser.mjs`가 두 화면에서 검사합니다(세 행은 바꾸기 전에 실패했습니다).

**3D 모델 화면**의 칸은 대부분 떠날 때 바로 쓰입니다. 제 단추가 있는 칸은 그렇지 않습니다. 해석 시각, 원천의 시간 창, 체적력, 초기
속도와 초기 변위, 재료 축과 그 회전, 습기 모델의 온도와 저장 시각입니다. 이런 칸에 적용하지 않은 글이 있으면 **Run**, **Save**,
**Save As**, Export는 아무것도 쓰거나 실행하지 않고, 그 양식을 열어 이름을 말합니다. *해석 시각에 적용하지 않은 글이 있습니다. 그 칸의 단추를
눌러 적용하거나 값을 되돌린 뒤 다시 하십시오.* 글은 트리의 다른 행이나 다른 모델을 열어도 남고, 그 행에 표시가 붙습니다(✎). 파일을 열거나 새로
고쳐서 글이 사라질 때는 먼저 묻습니다. 여기서도 반쯤 채운 "추가" 양식은 아무것도 멈추지 않으며, 그 행을 떠나면 남지 않습니다.

**바로 취소.** 2D physics에서 서버가 **Run**에 답하기 전에 누른 **Cancel**도 지켜집니다. 실행은 시작되자마자 취소되고 기록을
남기지 않습니다(*Run cancelled; no result was kept.*). 전에는 그 누름이 버려지고 실행이 끝까지 갔습니다.

**고친 내용.** 파일을 열어서 어느 파일에도 없는 고침이 사라질 때도 묻습니다(*In no file: Steady heat conduction (edits) and
Heated slab (1 run and edits). …*). 그 파일이 대신하는 모델만 말합니다.

| 여는 파일 | 대신하는 것 |
|---|---|
| 프로젝트 파일 | 광학·열전도·줄 가열 모델, 다중물리 모델, 3D 모델 |
| 다중물리 모델, 또는 광학·열전도·줄 가열 모델 파일 | 위의 앞 둘. 3D 모델은 그대로 |
| 3D 모델 | 3D 모델 |
| 전용 화면의 문서 | 그 화면의 문서. 화면이 스스로 묻고, 입자와 광선은 끝난 실행이 있을 때 묻습니다 |

저장한 모델이나 연 그대로인 모델은 묻지 않고 바꿉니다. 열전도와 줄 가열의 결과는 어느 파일에도 들어가지 않으며, 질문이 그렇게
말합니다. CAD 피처 목록의 양식에 적고 적용하지 않은 값이 있으면 Save는 아무것도 쓰지 않고 그 값의 이름을 말합니다. 3D
모델에서 제 단추가 있는 양식도 그렇습니다. *Save project, then open*이 저장하지 못했거나 그 저장을 취소하면 다른 파일을 열지 않습니다.

**새로 고친 뒤** 2D 자기, 판과 쉘, 2D 물리, 3D 골조에서 어느 파일에도 없던 고침과 실행은 Library의 *Kept in this browser* 아래에서
되살립니다. 화면마다 기록 하나이고, 다른 탭이나 새로 고치기 전의 화면이 쓴 것은 하나 더 남깁니다. 기록은 16 MiB까지이고, 넘으면
들어가는 만큼 새로운 실행만 문서와 함께 남기고 몇 개인지 Messages가 말합니다. 파일이 그 내용을 담으면 기록은 없어집니다. 적고 적용하지 않은 값과 입자와 광선의 실행은 남지 않습니다.

**저장.** 각 모델의 세션은 그 모델의 writer가 쓰므로 Studio가 그 모델에 쓰는 세션 파일과 같습니다. 세션
파일의 16 MiB 질문은 모델마다 그 이름과 함께 나옵니다(예: *Heated silicon waveguide: Session is 22 MB; the
limit is 16 MiB. Keep the maps…*). 파일 전체는 64 MiB 이하이며, 넘는 저장은 거부하고 내보낼 모델을 알립니다.
예: *The project is 71 MB, over the 64 MiB limit. Export Heated silicon waveguide (22 MB) to its own file, or
remove runs.* (16 MiB 이하 모델 두 개로는 지금 이 한계에 닿지 않습니다.) 알림은 하나이며 모든 모델을 말합니다:
*Saved Heater study to heater-study.json: Optical waveguide (2 runs, the comparison) and Heated silicon
waveguide (1 run, the without-heater result).* 또는 *Project file heater-study.json sent to your browser's
Downloads: …*, 그 뒤에 field나 map 없이 남은 실행. 다른 모델의 실행이 파일에 없다는 말은 **Export › Model with
runs (session file)…**에만 나옵니다.

**열기.** File › Open은 모든 검사를 통과한 뒤에만 프로젝트 파일을 읽으며, 그 전에는 탭에서 아무것도 바뀌지
않습니다. 하나라도 실패하면 *Project not opened: <이유> The current project is unchanged.*로 파일 전체를 거부하고,
작업 공간, 실행, Undo는 그대로입니다. 검사 순서:

1. 텍스트를 해석하기 전에 크기(64 MiB 이하), 그다음 올바른 JSON(맨 앞 byte order mark는 뺌)
2. 바깥 구조: `format`, `version` 1, 2 또는 3(더 새 버전은 이름을 들어 거부: *This project file is version 4, newer
   than this Studio reads (version 3). Open it in a newer Studio.*), 모르는 키 없음, 형식, id가 겹치지 않는 1–8개
   모델, 작업 공간 모델은 많아야 하나, 3D 모델(종류 `model3d`)은 버전 2에서 많아야 하나(*A project file holds at most
   one model3d model.*), 버전 3에서 많아야 넷(*A project file holds at most 4 model3d models.*), `active`가 그중 하나를 가리킴
3. 모델마다 종류와 세션 버전, 파일에서 다시 만든 세션 텍스트의 크기와 SHA-256(*Heated silicon waveguide changed
   after it was saved (its check value does not match).*), 그리고 세션 파일처럼 읽은 세션. 메시지마다 모델
   제목이 앞에 붙음
4. 다중물리 모델마다 Open session처럼 서버의 검사. 서버가 없으면 아무것도 열지 않음

프로젝트에서 읽은 결과는 파일에서 온 것으로 표시되고(*Loaded from file, not recomputed. Results match the
file's checksum.*), 열기는 실행을 시작하지 않습니다. File › Open으로 연 세션 파일이나 모델 파일은 전처럼 열리고
그 모델 하나를 담은 이름 없는 프로젝트가 됩니다. 그 뒤 Save는 이름을 묻고 세션 파일의 이름 위에 프로젝트 파일을
쓰지 않습니다. 이 브라우저에서 한 모델의 기록을 복원하면(Library의 **Continue where you left off** 버튼이나 Workspace tools) 프로젝트 안의 그 모델만
바뀝니다. 복원한 기록이 저장했던 프로젝트 파일과 같았으면(그 줄에 *same as …json, saved …*) 프로젝트가 그 파일과
이름을 다시 가리킵니다: 헤더는 *untitled-project · untitled-project.json · saved 2:24 PM*이 되고 File › Save는 그
파일에 쓰거나 그 이름을 제안합니다. 탭에 다른 모델이 함께 있으면 헤더는 *changed since*로 읽힙니다. round 19부터
저장했던 프로젝트 파일 이후로 바뀐 기록도 이름과 파일을 되살립니다: *y3-saved · y3-saved.json · changed since saved
06:15 AM · kept for recovery in this browser*. [세션 버전 12](#광학-세션-파일버전-12)부터 기록은 프로젝트 이름(`project`)도 담으므로, 저장하지 않고 연 파일의
기록도 프로젝트 파일 없이 이름을 되살립니다: *both-models · recovered from this browser · changed since both-models.json, not
saved · kept for recovery in this browser*(round 23, E5; 기록이 아직 그 파일과 같으면 *· as opened from both-models.json ·*, 파일
없는 기록이면 *· not saved to a file ·*), File › Save는
`both-models.json`을 제안하고 묻습니다. 이전 기록은 파일 이름만 담고 프로젝트 이름은 담지 않으므로 이름을 짐작하지
않습니다: 헤더가 출처를 밝힙니다, *Untitled project · recovered from a copy of both-models.json · not saved to a file ·
kept for recovery in this browser*. 상태 표시줄(*Recovered from this browser (opened from both-models.json; changed
since)*)과 같은 말입니다. 프로젝트를
File › Save하면 저장한 모든 모델의 브라우저 복구 기록이, 보이는 모델이든 아니든, 그 프로젝트 파일을 가리키므로
카드마다 가장 새 프로젝트 파일을 말합니다.

**파일.** 키가 이 순서인 compact JSON 객체 하나입니다.

```json
{"format":"openphysics-studio-project","version":1,"name":"Heater study","savedAt":"2026-11-23T13:15:00.000Z","studio":"0.0.2","active":"m2","models":[
 {"id":"m1","kind":"workspace","title":"Optical waveguide","card":"optical","bytes":7422,"digest":"sha256:…","session":{…}},
 {"id":"m2","kind":"multiphysics","title":"Heated silicon waveguide","card":"heated-waveguide","bytes":396949,"digest":"sha256:…","session":{…}}]}
```

(여기서는 여러 줄로 보였지만 파일에는 줄바꿈이 없습니다.) `name`은 프로젝트 이름(1–80자, 파일 이름 아님)입니다.
`savedAt`과 `studio`는 표시용입니다. `active`는 열 때 보일 모델의 id입니다. 모델마다 `id`(`m`과 숫자 1–3개, 저장해도
유지), `kind`(`workspace`: 세션 reader가 읽는 버전 6, 7, 9–14, 16의 광학 세션, `multiphysics`: 버전 8, 15, 17 세션, 이 Studio는
탭에 하나, 버전 1 파일에는 7개까지), 표시용 `title`과 `card`(`optical`, `heat`, `joule`, `heated-waveguide`
또는 `null`), 그리고 바뀌지 않은 `session`이 있습니다. 그 세션을 writer로 따로 쓰면 Studio가 쓰는 세션 파일과
바이트까지 같습니다(버전 7은 `JSON.stringify`, 버전 8과 9는 음의 0을 `-0.0`으로 유지). `bytes`와 `digest`는 그
텍스트의 UTF-8 길이와 `sha256:`입니다. 손상되거나 편집된 파일을 찾을 뿐 인증하지는 않으며, 버전 8과 9 안의 실행별
digest도 마찬가지입니다. 모델 하나는 16 MiB 이하라서 모든 모델을 이전 Studio가 여는 세션 파일로 여전히 내보낼
수 있습니다. **버전 2**(결정 F1)는 버전 1에 종류 `model3d`(카드 `layer-stack-3d`)를 더한 것이며, 그 세션은
[3D 모델의 세션 파일](#3d-모델실험적)입니다. Studio는 3D 모델이 있는 프로젝트만 버전 2로 쓰고, 없는 프로젝트는
전처럼 바이트까지 같은 버전 1로 씁니다. 버전 1 파일은 전처럼 읽습니다(버전 1 파일 안의 `model3d` 항목은 *of an
unknown kind*). **버전 3**(여러 3D 구성 요소, 2026-11-29 승인)은 버전 2에 `model3d` 항목을 넷까지 둔 것이며 새 키는
없습니다. 구성 요소 N은 `models`의 N번째 `model3d` 항목(Studio가 쓰는 순서)이고, 각 항목의 세션은 그 구성 요소의
실행(10개까지)을 담은 자체 3D 세션 파일로, **Export › Model with runs**가 그 구성 요소에 쓰는 것과 바이트까지 같습니다.
Studio는 프로젝트를 담는 가장 낮은 버전으로 씁니다: 3D 구성 요소가 없으면 버전 1, 하나면 버전 2, 둘에서 넷이면
버전 3이므로 버전 1과 2 파일은 전처럼 바이트까지 같습니다. 다섯 번째는 쓰기 전에 거부합니다(*A project holds at most
4 3D components; remove one first.*). 버전 3은 형식을 더한 것으로, 3D 구성 요소가 둘에서 넷일 때만 씁니다: 그 전의
Studio는 그런 파일을 이름을 들어 거부하고(*This project file is version 3, newer than this Studio reads (version 2).
Open it in a newer Studio.*), 둘은 서로의 버전 1과 2 파일을 읽습니다. `model3d` 항목이 하나인 버전 3 파일은 3D 모델 하나로 읽고 엽니다. 트리가 여러
구성 요소를 보여 주기 전까지 Studio는 둘에서 넷을 담은 프로젝트를 탭이 바뀌기 전에 열기를 거부합니다: *Project not
opened: This project holds 2 3D components; this Studio shows one 3D component per tab. The current project is
unchanged.* 모델의 종류는 그 세션과 맞아야 합니다: *Via in a layer stack (3D heat) is a model3d model, but its
session is of version 9 (an optical session).* 버전 1에 없는 것: 모델 사이의 비교, 정상 열과 Joule 가열 결과(입력은 작업 공간 모델에 있음), undo
기록, provider 목록, 실패하거나 멈춘 실행. 브라우저 복구는 전처럼 모델마다 기록하며 프로젝트 전체를 복원하지
않습니다.

**이전 Studio.** 프로젝트 파일은 이 Studio나 더 새 Studio가 필요합니다. 이전 Studio는 자체 메시지(*Session open
failed: Unsupported session format or run count. …*)로 거부하고 작업 공간을 그대로 둡니다. **File › Export › Model
with runs (session file)…**은 이전 Studio도 여는 파일을 씁니다.

**검사.** `tests/simcase/studio_project_file.cjs`는 형식을 검사합니다: −0.0, subnormal, 1e308, 2^31보다 큰
정수가 든 파일의 저장, 열기, 다시 저장이 바이트까지 같음(V-P1), 각 항목의 크기와 SHA-256이 node:crypto와
`tests/simcase/test_studio_project_file.py`의 Python hashlib와 같음(V-P2), 읽기 검사마다 그 메시지로 거부(V-P3),
16 MiB와 64 MiB 한계의 ±1 바이트, 64 MiB는 해석 전(V-P6). `tools/studio_browser/studio_project_browser.mjs`는
1440 × 900과 390 × 844에서 역할과 접근 가능한 이름으로 브라우저 단계를 밟습니다: 두 모델 실행, 프로젝트 이름
*Heater study*와 제안 이름 `heater-study.json`으로 Save As, 서버 재시작과 새 브라우저 프로필, File › Open, 두 모델이 실행 없이 같은 값을 다시 읽음(V-P7,
V-P13), 기억한 이름으로 다시 Save(V-P11), `window.showSaveFilePicker`에서 바꾼 저장 대화상자(V-P10), 손상된 파일
세 개를 탭 그대로 거부(V-P3). `--old-python`을 주면 이전 Studio에서 파일을 여는 것(V-P9)도 봅니다.

## 실행의 경고

실행이 끝나도 경고가 남을 수 있습니다. 흔한 범위를 벗어난 값, 축척이 이상한 형상, 층류 한계를 넘은 유동이 그렇습니다. 정상 열전도, Joule 가열,
3D 모델, 2D 자기, 판과 셸, 3D 골조, 2D 물리, 입자와 광선은 문서와 그 실행에서 나온 **모든** 경고를 결과 위에 보여 줍니다. `/`의 기존 화면, 광학 결과, 2D 열 → 광 모드 모델의 결과에는 아직 이 목록이 없습니다. [3D 사슬](#3d-사슬-전기전도--열--열응력)의 결과는 물리마다의 경고를 그 결과 페이지와 그 설정에 보여 주고, 결과의 첫 화면에 그 수를 적습니다. 한 줄에 코드, 문서 안의 위치, 설명을
적습니다. 문서가 받아들인 경고(`accept`)는 그 까닭과 함께 목록에 남고, 받아들이는 방법을 알리는 문장은 빠집니다. 경고가 없으면 아무것도 나오지 않습니다.
2D 물리에서는 화면이 스스로 더하는 것도 문서의 경고 다음에 나옵니다. 음향에서는 맞지 않는 파워 수지와 엔진의 경고, 그리고 음향·전기화학·접촉에서는
기본 경계와 같은 설명(I 코드)입니다. *실행 1이 경고 2개와 함께 끝났다*는 개수에는 설명을 세지 않습니다.

골조에서 나올 수 있는 경고는 둘입니다. 흔한 범위를 벗어난 재료 값이나 중력(`W-MAGNITUDE`)과, 피코미터 격자로 옮겨진 절점
좌표(`W-PM-ROUNDING`)입니다.

`{"value": …, "accept": {…}}`로 적은 값은 3D 모델, 3D 골조, 2D 물리, 과도 자기, 판과 셸, 다중물리 모델의 화면에서 값만 보여 주고 값만 고칩니다. 확인하고 실행하고
저장하는 문서는 그 값이 그대로인 동안 까닭을 지닙니다. 값을 바꾸면 까닭이 빠지고, 이전 값으로 돌아오면 다시 붙습니다. 판의
겹 같은 목록에서는 항목을 옮기거나 지우면 까닭이 제 항목을 따라갑니다. 어느 항목의 까닭인지 가릴 수 없으면 떼고 그렇게 말합니다.

자세한 설명은 영어입니다. 작업 공간의 언어가 한국어이면(주소의 `?lang=ko` 또는 CAD 화면에서 고른 언어) 제목과, 코드마다의 짧은 한국어 문장이
앞에 옵니다.

3D 모델, 2D 자기, 판과 셸, 3D 골조, 2D 물리의 실행은 기록의 `warnings`에 경고를 남기므로 세션 파일에도 들어갑니다. 입자와 광선의 실행도 남기지만 저장하지는 않습니다. 경고가 없는 실행에는 이 키가
없습니다.

판과 셸이나 2D 자기에서 실행이 실패하면 그 전에 끝난 실행의 결과가 화면에 남습니다. 그 위에 어느 실행의 결과인지 한 줄로 알립니다.

검사: `tests/simcase/test_studio_run_warnings.py`와 `studio_run_warnings.cjs`.

## 치수 스케치 CAD 문서

3D 모델 라이브러리에서 **빈 CAD 스케치**를 엽니다. XY 격자에서 직사각형의 첫 꼭짓점과 대각선 반대쪽 꼭짓점을 차례로 클릭합니다. 클릭한 점은 1 mm 간격에 맞춰지고 첫 꼭짓점의 위치는 고정됩니다. 첫 점만 찍은 상태에서 Esc를 누르면 다시 그릴 수 있습니다. 닫힌 윤곽에는 계산된 면적과 자유도가 표시됩니다. 정확한 너비와 높이를 입력해 **치수 적용**을 누르거나, 그대로 **돌출 깊이**에 양수를 입력하고 **돌출하기**를 누릅니다. 완성된 예제는 **치수 스케치**에서 열 수 있습니다.

20 × 10 mm 직사각형을 5 mm 돌출하면 면 6개와 부피 1,000 mm³가 표시됩니다. 너비만 25 mm로 바꾸고 적용하면 부피는 1,250 mm³가 됩니다. **실행 취소**와 **다시 실행**으로 작도, 돌출, 치수 편집을 한 단계씩 되짚을 수 있습니다. **파일 → 다른 이름으로 저장**은 현재까지 완료된 명령을 기록합니다. **파일 → 열기**로 다시 열면 스케치 또는 입체가 재생성되고 치수를 계속 편집할 수 있습니다.

3D 세션의 CAD 문서는 `format: "openphysics-cad"`, 버전 1, 모델 이름, 길이 단위(`mm` 또는 `m`)와 명령 순서를 저장합니다. XY 평면의 `sketch`에는 점·선과 첫 점 위치 고정(원점에서는 원점 일치)·수평·수직·길이 구속이 있습니다. 문서 안의 각 ID는 고유합니다. `set_dimension`은 길이 구속의 ID를 참조합니다. `extrude`는 피처·스케치·출력 바디의 ID와 문서 단위의 양수 깊이를 담습니다. 서버는 최종 치수로 완전히 구속된 닫힌 윤곽 하나를 풀고 +Z로 돌출합니다. 표시 메시와 질량 특성은 열 때마다 서버가 계산합니다. 잘못된 치수나 열린 윤곽이 들어오면 마지막 유효 모델을 유지합니다. 기존 해석 프로젝트는 종전 문서 형식으로 열고 계산합니다.

안정된 ID, 단위, 작업면, 여러 면 조건, 위상 변경 때 면을 따라가는 규칙을 담은 이 문서의 계획된 버전 4는 [CAD 문서 버전 4 계약](cad_document_v4.md)에 적었습니다. Studio는 버전 1–17을 읽고 버전 17로 저장합니다(아래). 버전 1–3 파일은 메모리에서 올립니다. 치수 편집은 해당 구속에 합치고, 모든 명령과 조건에 ID를 주며, 고정 온도와 재선택 대기 온도는 각각 조건 하나가 됩니다. 더 새 버전의 파일은 `CAD_VERSION_NEWER`로 거부하고 현재 프로젝트를 유지합니다. **파일 › 열기…**는 날것의 CAD 문서(`format`이 `openphysics-cad`인 `.json` 파일)도 실행 없는 3D 모델로 엽니다. 세션의 문서와 똑같이 읽고 다시 만들며, 거부도 같습니다. **윤곽 꼭짓점**에서 옆면을 고른 뒤 **중점에 꼭짓점 추가**를 누르면 모양을 바꾸지 않고 그 옆면을 둘로 나누고, **끝 꼭짓점 삭제**를 누르면 그 옆면 끝의 모서리를 지워 두 옆면을 잇습니다. 옆면에 **너비** 같은 구동 길이가 있으면 그 치수는 옆면 시작점에서 새 꼭짓점까지의 첫 구간에 남아 그 구간의 길이를 받고, 새 구간은 자기 길이를 따로 받습니다. 바뀐 옆면의 조건은 분할이나 병합 뒤처럼 선택을 묻습니다. **길이 단위**를 고르면 형상을 움직이지 않고 저장된 모든 길이를 `mm`, `cm`, `m`, `in`으로 다시 씁니다. 이 변경은 **실행 취소** 한 단계입니다. 임의 평면과 면 위의 스케치, 원과 원호, 회전·구멍·불리언 피처, 피처 트리를 담은 버전 5는 [CAD 문서 버전 5 계약](cad_document_v5.md)에 적었습니다. Studio와 작업기는 버전 5를 읽고 검사하며, 버전 1–4를 버전 5로 올립니다. 각 스케치에 빈 `arcs`와 `circles`가, 각 돌출에 `"operation": "new"`와 `"flip": false`가 붙습니다. 작업기는 기본 평면과 명시 작업면 위의 버전 5 스케치를 풀고([아래](#스케치와-스케치-평면)), 바디 하나나 여럿에 돌출, 회전, 구멍, 불리언을 만듭니다([피처, 바디, 면 출처](#피처-바디-면-출처)). 버전 6은 재료, 맞닿은 바디 사이 경계면, 대류·열유속·국부 메시 크기 조건, 모든 모델의 메시와 정상 열해석을 더하며 [CAD 문서 버전 6 계약](cad_document_v6.md)에 적었습니다. Studio와 작업기는 버전 6을 읽고 검사하며, 버전 1–5를 버전 6으로 올립니다. 명령 뒤에 빈 `materials`, `bodies`, `interfaces` 목록이 붙고 나머지는 그대로입니다. [CAD 문서 버전 7 계약](cad_document_v7.md)에 적은 버전 7은 문서 안에 두는 STEP 파일, 가져오기, 필렛, 모따기, 면 편집을 더합니다. Studio와 작업기는 버전 7을 읽고 검사하고 저장하며, 버전 1–6을 버전 7로 올립니다. `next_id` 뒤에 빈 `files` 목록이 붙고 나머지는 그대로입니다. [CAD 문서 버전 8 계약](cad_document_v8.md)에 적은 버전 8은 모든 바디의 열린 면이 있는 셸, 피처의 선형·원형·대칭 패턴, 중립면을 기준으로 한 구배를 더합니다. Studio와 작업기는 버전 8을 읽고 검사하고 저장하며, 버전 1–7을 버전 8로 올립니다. 바뀌는 것은 버전뿐입니다. 작업기는 셸, 패턴, 구배를 만듭니다(5b단계). [CAD 문서 버전 9 계약](cad_document_v9.md)에 적은 버전 9는 직선과 원호로 된 경로나 나선을 따라 가는 스윕과, 닫힌 단면 둘 이상을 잇는 로프트를 더합니다. Studio와 작업기는 버전 9를 읽고 검사하고 저장하며, 버전 1–8을 버전 9로 올립니다. 바뀌는 것은 버전뿐입니다. 작업기는 스윕과 로프트를 만듭니다(5c단계). [CAD 문서 버전 10 계약](cad_document_v10.md)에 적은 버전 10은 문서에 두는 스터디로 과도 열, 정상 전기 전도, 줄 발열을 더하고 면에 전기 조건을 더합니다. Studio와 작업기는 버전 10을 읽고 검사하고 저장하며, 버전 1–9를 버전 10으로 올립니다. 버전이 바뀌고 빈 `studies` 목록이 붙습니다. 스터디 풀이는 만드는 중입니다(6a단계). [CAD 문서 버전 11 계약](cad_document_v11.md)에 적은 버전 11은 선형 탄성 구조 스터디와 열-구조 스터디, 탄성 재료 속성, 면의 구조 지지와 하중을 더합니다. Studio와 작업기는 버전 11을 읽고 검사하고 저장하며, 버전 1–10을 버전 11로 올립니다. 바뀌는 것은 버전뿐입니다. 구조 풀이는 만드는 중입니다(6b단계). [CAD 문서 버전 12 계약](cad_document_v12.md)에 적은 버전 12는 한 스터디를 매개변수 하나의 여러 값으로 돌리는 훑기, 실행 비교, 내보내기를 더합니다. Studio와 작업기는 버전 12를 읽고 검사하고 저장하며, 버전 1–11을 버전 12로 올립니다. 바뀌는 것은 버전뿐입니다. 훑기 실행, 비교, 내보내기는 만드는 중입니다(6c단계). 버전 13은 [CAD 문서 버전 13 계약](cad_document_v13.md)에 정했으며 부품 인스턴스의 조립체를 더합니다. `kind`가 없는 버전 13 파일은 부품 문서이며, Studio와 작업기는 그것을 읽고 검사하고 저장하고 버전 1–12를 그것으로 올립니다. 바뀌는 것은 버전뿐입니다. 둘은 조립체도 같은 거부, 포인터, 매개변수로 똑같이 읽고 검사합니다. Studio는 계약 8절의 연산으로 조립체를 편집하고 그 구속을 풉니다. 조립체도 부품처럼 메시를 만들고 실행하며, 결과는 바디마다 인스턴스 이름을 씁니다([조립체](#조립체버전-13)). 버전 14(7b단계, 온도에 따르는 재료와 연성 풀이)는 Studio와 작업기가 읽고 저장하며, 버전 1–13은 판만 바뀌어 그것으로 올라갑니다. 둘은 그 온도 표(켈빈에 대한 전기 전도도, 영률, 열팽창)와 스터디의 `coupling`을 같은 거부와 포인터로 똑같이 읽고 검사합니다. 버전 15(7d단계, 스터디마다의 메시와 메시 사이 장 옮기기)는 Studio와 작업기가 읽고 저장하며, 버전 1–14는 판만 바뀌어 그것으로 올라갑니다. 둘은 스터디의 메시 설정(`mesh`, 줄 발열 스터디의 `electric_mesh`, 열 스터디를 지정하지 않은 열-구조 스터디의 `heat_mesh`)을 같은 거부와 포인터로 똑같이 읽고 검사합니다. 그것으로 메시하는 일과 메시 사이 옮기기는 만드는 중입니다. Studio의 편집 연산은 그런 속성을 표로 바꾸고 되돌리며 스터디의 `coupling`을 더하고 바꾸고 지우고, Studio는 연성 실행 기록 `cad-joule-v3`과 `cad-structural-v3`을 읽습니다. 연성 풀이는 만드는 중입니다. 표, 연성, 완화는 [온도에 따르는 재료와 연성 스터디](cad_coupled_studies.md)가 설명합니다.

화면이나 면 목록에서 면을 클릭해 선택합니다. Shift, Ctrl, Cmd를 누르고 클릭하면 면을 선택에 더하거나 뺍니다. 가져온 파일의 면은 STEP이나 IGES 엔티티 번호와 곡면 종류로 이름이 붙습니다. 예: *면 297 · 평면*, *면 12 · 원기둥*(원뿔, 구, 원환, B-스플라인 곡면도; 그 밖의 곡면은 종류 없음). 평면과 원기둥은 위치도 문서 단위로 알립니다. 축에 수직인 평면은 그 위치로(*면 345 · 평면 x = −400 mm*), 다른 평면은 법선으로(*평면, 법선 (0.707, 0, 0.707)*), 원기둥은 지름과 축으로(*면 302 · 원기둥 ⌀40 mm, z 방향*) 적고, 이름이 같은 면은 번호로 구별합니다. Studio는 바디를 가져온 모델에서만 작업기에 이 형상을 묻습니다(버전 16 10절). 종류는 이름 글자에만 붙고, 면의 참조는 `body3/import2/face/297` 그대로입니다. 아랫면은 **보기 방향**을 −Z로 바꾸면 보입니다. 선택한 면의 조건은 **고른 면의 조건**([버전 6](#재료-경계면-조건버전-6))에서 적용합니다. 종류를 **고정 온도**로 두고 1~2,000 K 범위의 온도를 입력해 **고른 면에 적용**을 누르면, 선택한 모든 면이 그 온도의 조건 하나가 됩니다. 한 조건의 면을 그대로 선택하면 그 값을 고치고, 조건 없는 면을 더 고르면 조건을 넓힙니다. 한 면에는 열 조건이 하나까지이므로, 조건의 면 일부만 고르거나 두 조건의 면을 함께 고르면 `CAD_CONDITION_OVERLAP`으로 거부합니다. 조건 하나에는 면이 128개까지 들어갑니다. 더 많이 고르면 적용은 아무것도 바꾸지 않고 고른 개수와 함께 그렇게 알립니다. 넓이당으로 주는 조건(온도, 대류, 열유속, 압력, 지지)은 같은 값으로 나눠 적용하고, 면 전체에 걸리는 합인 힘은 나누면 조각마다 힘 전체가 걸리므로 면을 더 적게 고릅니다. 모델의 다른 목록이 한도를 넘어도(필렛이나 모따기 하나에 모서리 64개, 면 편집·구배·셸 하나에 면 128개, 조건 130개, 재료나 맞닿은 바디 설정 128개) 생길 개수와 한도를 함께 알리며 거부하고, 조건이 130개를 넘으면 종류와 값이 같아 하나로 합칠 수 있는 조건도 알립니다. 힘은 알리지 않습니다: 힘은 그 면들 전체에 걸리는 합이라 둘을 합치면 합이 하나만 걸립니다. 모서리가 64개를 넘는 필렛이나 모따기의 메시지는 모서리 64개 이하의 필렛으로 나누되 한 꼭짓점에서 만나는 모서리는 같은 필렛에 넣으라고 덧붙입니다. NIST CTC-01에서 모서리 40개씩 아무렇게나 나눈 두 필렛은 앞의 필렛이 바꾼 모서리를 만난 둘째에서 거부되었고, 그런 모서리를 함께 둔 두 필렛은 재생되었습니다. 라운드가 많이 만나는 CTC-05와 FTC-06에서는 나눠도 거부되거나 다시 만들기 시간을 넘었으므로, 그런 부품은 원래 CAD 프로그램에서 라운드를 넣는 편이 확실할 수 있다고 알립니다. **고른 면을 열 조건에서 빼기**, **조건 삭제**, **실행 취소**, **다시 실행**으로 조건을 편집하고, **이 조건의 면 선택**으로 조건의 면을 선택합니다. +Z 방향으로 돌출한 평판의 시작면은 −Z에서, 끝면은 +Z에서 선택할 수 있습니다.

고정 온도가 있는 CAD 문서는 버전 2로 저장합니다. `fixed_temperatures`의 각 항목은 논리 면 참조와 온도 `kelvin`을 담습니다. 면 참조를 해석 경계 이름으로도 사용합니다. 바디·피처·스케치 ID 뒤에 `start`, `end` 또는 `side/<선 ID>`가 붙습니다. 재생 응답에는 열 모델의 `prescribed_temperature` 형식으로 각 경계 이름과 온도가 담깁니다. 재생할 때마다 SolidCore 돌출 이력으로 현재 표시 삼각형의 면을 찾습니다. 하나의 면을 가리킬 때만 온도를 지정할 수 있습니다. 버전 2 파일에 찾을 수 없는 참조나 중복 지정이 있으면 오류를 표시하고 현재 프로젝트를 유지합니다. 기존 버전 1 형상 파일도 열 수 있습니다.

`pip install "openphysics[cad]"`가 네이티브 작업자를 같은 릴리스의 휠로 설치합니다(Linux x86_64·aarch64, macOS arm64·x86_64, Windows x86_64). 직접 빌드하려면 SolidCraft v0.55.0의 `021f71592a29056834e713a49926b41980b15825` 커밋을 체크아웃하고 Rust 1.99.1을 설치합니다. OpenPhysics 소스에서 `python tools/studio_cad/build.py <원본경로> <출력실행파일>`을 실행합니다. Studio 실행 시 `OPENPHYSICS_CAD_WORKER`에 실행 파일 경로를 지정하거나 PATH에 `openphysics-cad-worker` 이름으로 둡니다. Studio는 `OPENPHYSICS_CAD_WORKER`, 설치된 `openphysics-cad-worker` 휠의 실행 파일, PATH의 `openphysics-cad-worker` 순서로 작업자를 찾습니다. Studio는 이 가운데 무엇을 쓸지와 관련 버전을 알려 줄 수 있습니다([CAD 지원](cad_support.md#studio가-실행하는-작업기)). `python tools/studio_cad/build_wheel.py <원본경로> <출력디렉터리>`는 같은 실행 파일을 고지와 함께 빌드하는 플랫폼용 휠로 묶습니다(`--strip`을 주면 디버그 정보를 지웁니다. Windows에서는 디버그 정보가 실행 파일 옆 .pdb에 있습니다). 이 휠은 아직 배포하지 않습니다. `python tools/studio_cad/build.py <원본경로> <출력실행파일> --test`는 작업자 대신 작업자의 단위 시험(`#[cfg(test)]` 모듈)을 Rust 시험 실행 파일로 빌드하며, 그 파일을 바로 실행합니다. 빌드는 실행 파일 옆에 제3자 고지도 씁니다(`<출력실행파일>.notices.txt`). 내용은 `openphysics-cad-worker --notices`의 출력, [`tools/studio_cad/THIRD_PARTY_NOTICES`](../../../../../../tools/studio_cad/THIRD_PARTY_NOTICES)와 같습니다. 실행 파일을 복사해 둘 때는 고지도 함께 두세요([소스에서 빌드하는 실행 파일](../../third-party.md#소스에서-빌드하는-실행-파일)). 작업자는 표준 입력의 JSON을 읽습니다. Studio는 작업자 프로토콜 4와 고정 커널 리비전을 확인합니다. 프로토콜 3은 각 면에 `sources`를, 응답에 `unresolved_sources`를 더하고 커널 거부에 고정 코드를 붙였습니다([CAD 문서 버전 4](cad_document_v4.md#작업기-응답프로토콜-3)). 프로토콜 4는 `bodies`로 답하고, 각 바디는 `measure`, `face_table`, 화면용 `mesh`를 가지며, 각 면에는 `surface` 종류가 붙습니다([버전 5, 7절](cad_document_v5.md#7-면-출처와-참조)). 체적 메시를 생성하려면 컴파일된 커널을 포함한 meshloom도 필요합니다. 작업기가 없으면 CAD 요청은 `CAD_WORKER` `missing`으로 거부되고, Studio는 무엇을 설치할지 알립니다. `pip install "openphysics[cad]"`로 설치하는 이 릴리스의 CAD 작업기나, 이 소스로 지은 작업기를 가리키는 `OPENPHYSICS_CAD_WORKER`입니다. 다른 릴리스의 작업기는 `CAD_VERSION` `worker`로 거부되며, Studio는 문서 버전을 지원하지 않는다고 말하는 대신 양쪽의 프로토콜과 커널 커밋, 그리고 같은 해결책을 알립니다. 답은 하지만 평면 경계 변환기나 휘어진 모서리의 점이 없는 작업기(`worker_feature`)도 같은 방식으로 알립니다.

**체적 메시**에서 목표 요소 크기를 mm로 입력하고 **사면체 메시 생성**을 누릅니다. 곡면과 구멍이 난 면을 포함해 모델의 모든 바디가 사면체로 채워집니다(버전 6부터. 이 패널의 첫 판은 모든 면이 평면이고 각 면이 고리 하나로 둘러싸인 바디 하나만 받았고, 다른 모델은 `CAD_MESH_UNSUPPORTED`와 사유 `bodies`, `curved`, `inner_loop`로 거부했습니다). 미해결 조건은 먼저 거부합니다(`CAD_UNRESOLVED`). 정상 상태 열 해석도 같은 순서로 거부하고, 그다음에야 지정 온도를 요구합니다(`CAD_HEAT_ANCHOR`). 이 거부는 모델의 오류가 아니므로 모델은 계속 편집하고 저장할 수 있습니다. 합치기로 합쳐진 덮개처럼 참조가 없는 면은 내부 태그로 메시를 만들고 단열 면으로 풉니다. 그 태그는 면 이름으로 보이거나 저장되지 않습니다. 경계 삼각형을 클릭하면 원래 CAD 면의 이름과 지정 온도를 확인할 수 있습니다. **CAD 입체 보기**로 원래 화면으로 돌아갑니다. 형상을 편집하면 메시를 다시 생성하세요. 서버는 최근 사용한 CAD 메시 4개를 보관합니다. 형상·면 이름·요소 크기·커널 또는 변환기 버전이 같으면 기존 메시를 재사용합니다. 온도만 바꾸어도 같은 메시를 쓸 수 있습니다. 목표 크기와 생성된 메시는 현재 화면에서 사용합니다.

### 부품 크기에서 고른 크기

새 부품의 크기 칸은 2 mm에서 시작합니다. 첫 바디가 생기면(가져오기, 첫 돌출, 실행 없이 저장된 문서 열기) Studio는 이
칸을 바디들을 감싸는 상자의 대각선 / 20으로, 유효숫자 세 자리로 정하고(문서 길이 단위와 상관없이 mm), 칸 옆에 그렇게
정했다고 적습니다. 예: «46.5 mm, 부품 크기(대각선 / 20)에서 고른 값입니다. 바꾸려면 직접 입력하세요». 값을 입력하면 이
안내는 사라집니다. 첫 바디 전에 입력한 크기, 문서를 열 때의 마지막 실행 크기(2 mm라도), 나중에 생긴 바디는 칸을 바꾸지
않습니다. 바디가 없을 때까지 되돌리면, 칸이 고른 값 그대로인 동안에는 다음 첫 바디가 다시 고릅니다. 메시 양식,
**사면체 세기**, 스터디 실행은 모두 이 한 칸을 읽습니다. 대각선 / 20은 출발점일 뿐 부품을 판단한 값이 아닙니다. 작은
부품은 2 mm보다 고운 메시를 받고, 크고 얇은 판은 두께보다 큰 크기를 받는데 굽힘 결과에는 더 작은 크기가 필요합니다.
크기가 맞지 않으면 세기와 거부 메시지가 알려 줍니다.

`POST /api/model3d/cad/mesh`에 `doc`와 `h_mm`를 전달하면 체적 통계, 경계별 메시 면적 합과 CAD 면적, `volume_mesh`를 받습니다. 각 배열은 리틀엔디언 base64입니다. `nodes_m`는 m 단위 절대 XYZ 좌표(float64), `tetrahedra`는 0부터 세는 절점 번호 4개(uint32), `regions`는 `region_names`의 인덱스(uint32)입니다. `boundary_faces`에는 CAD 면 이름별로 바깥쪽을 향하는 삼각형의 절점 번호 3개(uint32)가 담깁니다. 모든 외부 삼각형이 정확히 한 면에 속하고 각 사면체의 부호 있는 체적이 양수인지 검사합니다. 전체 부피와 각 경계의 면적 합은 커널값 대비 상대오차 10⁻⁶ 이내여야 합니다.

### 스케치와 스케치 평면

버전 5 스케치는 기본 평면, 명시 작업면, 또는 모델의 평면 면에 붙은 작업면 위에 놓입니다. 면에 붙은 작업면은 면의 바깥쪽 법선 방향으로 `offset`만큼 옮길 수 있습니다. 기본 평면은 오른손 좌표계입니다. `XY`는 스케치 x → +X, y → +Y, 법선 +Z이고, `YZ`는 x → +Y, y → +Z, 법선 +X이며, `ZX`는 x → +Z, y → +X, 법선 +Y입니다. 명시 작업면은 문서 단위의 `origin`, `x_axis`, `normal`을 가지며 스케치 y는 normal × x입니다. 20 × 10 mm 사각형을 `YZ` 위에서 5 mm 돌출하면 0 ≤ x ≤ 5 mm를 채우고, `start` 면은 평면 위에, `end` 면은 x = 5 mm에 놓입니다. z = 7.5 mm에 있고 법선이 −Z인 명시 평면에서는 2.5 ≤ z ≤ 7.5 mm를 채우고 스케치 y는 −Y 쪽을 향합니다. 면 위의 스케치는 [버전 5 계약](cad_document_v5.md#4-작업면) 4절대로 그 면을 만든 피처에서 좌표계를 받으므로, 치수가 바뀌면 면과 함께 움직입니다. 면은 그 스케치 앞의 명령이 만든 모델에서 찾습니다. 거기서 풀리지 않는 면 참조는 작업면의 `on_face`에서 `CAD_REF_UNRESOLVED`로, 평면이 아니거나 좌표계 규칙이 없는 종류의 면(원호의 옆면, 회전 옆면, 구멍 벽)은 `CAD_PLANE_FACE`로 거부합니다.

스케치는 점, 선, 원호, 원을 담습니다. `construction`으로 표시한 곡선은 구속에는 참여하지만 윤곽에는 들어가지 않습니다. 구속은 `fixed`, `origin`, `coincident`, `point_on`, `midpoint`, `horizontal`, `vertical`, `parallel`, `perpendicular`, `equal`, `tangent`, `concentric`이고, 치수는 `length`, `coordinate`, `distance`, `radius`, `diameter`, `angle`(도 단위)입니다. `coordinate`는 부호가 있어서, 평면 좌표계에서 점을 주어진 x나 y에 놓으며 0이나 음수도 됩니다. 선까지의 `distance`는 선에 수직으로 잽니다.

재생할 때마다 `sketches` 아래에 각 스케치의 `degrees_of_freedom`, 아직 정해지지 않은(`free`) 점과 곡선, `conflicting`과 `redundant` 구속을 알려 줍니다. 구속은 저장된 순서대로 봅니다. 앞에서 유지한 구속과 함께 성립할 수 없는 구속은 충돌이고, 그 구속들이 이미 함의하는 구속은 중복입니다. 둘 다 유지하지 않으며, 자유도는 유지한 구속만으로 셉니다. 모서리가 원점에 있고 변이 수평·수직이며 아랫변과 오른변에 치수가 있는 20 × 10 mm 사각형을 예로 듭니다. 윗변에 30 mm 길이를 더하면 그 구속 하나만 충돌이고, 대신 20 mm를 더하면 그 구속 하나만 중복입니다. 어느 쪽이든 사각형의 자유도는 0으로 남습니다. 오른변 길이가 없으면 자유도는 1이고, 빠진 높이가 정했을 점과 선이 `free`로 나옵니다. 아직 어떤 피처도 쓰지 않는 스케치는 그런 상태로 둘 수 있습니다. 저장된 점에서 시작해 풀고, 응답에 무엇이 정해지지 않았는지 보여 줍니다. `points_mm`는 풀린 모든 점을 점 ID별로 그 평면 좌표계에서 줍니다.

피처는 곡선이 닫힌 고리를 이루고 각 곡선 끝이 다른 곡선 끝 정확히 하나와 만나는 스케치를 씁니다. 두 끝은 같은 점을 가리키거나, 유지한 `coincident` 구속으로 이어진 점을 가리키면 만납니다. 그렇지 않으면 피처를 `CAD_SKETCH_OPEN`으로 거부합니다. 스케치의 자유도는 0이어야 하고 충돌이나 중복 구속이 없어야 하며(`CAD_SKETCH_CONSTRAINTS`, `params`에 스케치의 진단을 담음), 고리끼리 교차하거나 닿으면 안 됩니다(`CAD_SKETCH_PROFILE`). 거부는 이 순서로 확인합니다. 다른 고리 안의 고리는 그 고리의 구멍이고, 구멍 안의 고리는 새 영역입니다. 지름 4 mm 원을 안에 둔 20 × 10 mm 사각형은 넓이 200 − 4π mm²의 영역 하나입니다. 곡선 없이 점만 있는 스케치는 구멍 피처에 씁니다.

### 피처, 바디, 면 출처

버전 5 문서의 명령은 피처 목록이며 순서대로 재생합니다. 각 피처는 `body`에 자기가 만드는 바디(연산 `new`)나 바꾸는 기존 바디를 적습니다. **돌출**은 스케치의 모든 영역을 스케치 법선 방향으로 `depth`만큼, `flip`이면 반대로 밉니다. 어느 쪽이든 `start` 면은 스케치 평면에, `end` 면은 깊이에 놓입니다. `join`, `cut`, `intersect`이면 그 바디와 합칩니다. **회전**은 윤곽을 `axis`(`x`, `y`, 또는 스케치의 보조선) 둘레로 축 방향에 대해 반시계 방향(오른손, `flip`이면 시계 방향)으로 `angle`도 돌립니다. 윤곽은 축의 한쪽에 있어야 하고 축에 닿아도 됩니다. 그렇지 않으면 `CAD_REVOLVE`(`params.reason` `axis` 또는 `crosses`)로 거부합니다. `XY` 위에서 `y` 축으로부터 10–15 mm에 있는 5 × 8 mm 사각형을 4분의 1 바퀴 돌리면 끝 면이 z = −12.5 mm에 놓입니다. 한 바퀴를 돌리면 덮개가 없습니다. **구멍**은 점만 있는 스케치의 각 점에서 스케치 평면부터 법선 반대쪽으로 지름 `diameter`의 원기둥을 하나씩 파며, 깊이 `depth`의 평평한 바닥까지 또는 `"through"`로 바디 전체를 뚫습니다. 평면은 바디 밖에 있어도 됩니다. **불리언**은 `body`를 `tools`와 합치거나 빼거나 교차하고, 도구 바디는 사라집니다.

재생이 끝나면 모든 바디는 연결된 솔리드 하나입니다. 결과가 비거나, 여러 조각으로 나뉘거나, 도구가 바디와 만나지 않으면 `CAD_BOOLEAN`(구멍은 `CAD_HOLE`)과 `params.reason` `empty`, `disconnected`, `apart`로 거부합니다. 도구는 부피가 겹칠 때만 바디와 만나므로, 바디의 면에 맞닿기만 한 자르기는 `apart`이고 모서리만 공유하는 합치기는 `disconnected`입니다. 거부한 피처는 마지막 유효 모델을 그대로 둡니다.

작업기는 위치가 아니라 커널의 정확한 면 이력으로 모든 면에 이름을 붙입니다. 각 면은 자기를 만든 스케치 곡선, 덮개, 구멍 벽과 바닥의 `sources`를 뒤의 피처를 거쳐서도 지닙니다. 뒤의 피처가 남기거나 다듬은 면은 출처를 그대로 지닙니다. 합치기나 합집합은 모서리를 맞댄 같은 평면의 면을 한 면으로 합치고 그 면은 두 출처를 모두 적으며, 뒤의 피처가 나눈 면의 조각은 모두 같은 출처를 받습니다. 다른 면이 지니지 않는 출처를 정확히 하나 가진 면만 참조를 가지므로, 합쳐진 면과 나뉜 조각은 참조가 없고 조건을 받을 수 없습니다. 스케치 곡선 하나는 면 하나를 만듭니다. 원을 돌출하면 원통 옆면 하나가 생기고 이름은 `…/side/<circle>`입니다. 구멍의 면은 `<body>/<hole>/<sketch>/wall/<point>`와 `…/floor/<point>`입니다. 피처가 면을 다른 바디로 옮기면 조건이 따라가고, 면이 나뉘거나 합쳐지면 조건은 후보 없이 미해결(`split` 또는 `merge`)이 되며, 피처를 지우거나 그 `operation`을 바꾸면 그 면들의 조건은 미해결(`deleted`)이 됩니다.

### CAD 면 드래그와 온도 경계 재선택

CAD 화면에서 **면 밀기/당기기**를 켜고 돌출 끝면을 끌면 깊이가 0.1 mm 단위로 바뀝니다. 윤곽선으로 치수를 확인한 뒤 마우스를 놓으면 편집 한 건이 적용됩니다. Esc를 누르면 취소됩니다. 한 꼭짓점이 고정되고 너비와 높이가 치수로 구속된 직사각형에서는 고정점 반대쪽 옆면을 끌어 해당 치수를 바꿀 수 있습니다. 시작면은 스케치 평면에 고정됩니다. 드래그 후 현재 모델에서 **정상 열해석 실행**을 누르고, **실행 취소**를 한 번 누른 뒤 다시 해석하면 두 두께의 열전달률을 비교할 수 있습니다.

직선 옆면을 선택하고 **옆면을 중점에서 나누기**를 누르면 두 면이 생깁니다. 한쪽을 선택하고 **두 옆면 다시 합치기**를 누르면 원래 옆면으로 돌아갑니다. 후속 면이 하나뿐인 면의 조건은 그 면을 따라갑니다. 두 절반을 합칠 때는 조건 하나가 두 절반을 모두 가졌을 때에만 합친 옆면에 조건이 남습니다. 그 밖에는 영향을 받은 조건마다 후보 면과 함께 미해결 항목(**면 분할**, **면 병합**, **면 삭제**)이 생깁니다. 면을 선택해 **선택한 면 사용**을 누르거나 **후보 면 모두 사용**을 누르세요. Studio가 후보를 스스로 적용하지는 않습니다. **조건 삭제**는 언제나 쓸 수 있고 미해결 항목도 함께 지웁니다. 미해결 조건이 하나라도 있으면 Studio와 서버가 현재 모델의 메시 생성과 해석을 `CAD_UNRESOLVED`로 거부하고 그 조건을 알려 줍니다. 저장된 결과의 재계산은 그 결과에 담긴 문서를 씁니다. 분할 이력과 재선택 대기 조건은 저장했다가 다시 열어도 유지됩니다. 예전에는 버전 3으로 저장했고, 이제는 버전 4처럼 미해결 항목을 가진 버전 5 조건으로 저장합니다. 다음 단계의 면 추적이 통과해야 할 사례는 [CAD 면 추적 수용 기준](cad_face_tracking_acceptance.md)에 등록되어 있습니다.

### CAD 편집의 실행 취소와 다시 실행

CAD 문서에서 사용자가 한 동작 하나가 **실행 취소** 한 단계입니다.

- 직사각형 그리기
- 돌출
- **치수 적용** 한 번(치수를 여러 개 바꿔도 한 단계)
- 면 드래그(마우스를 놓을 때 기록하며 Esc는 아무것도 기록하지 않음)
- 온도 적용 또는 삭제
- 옆면 나누기나 합치기와 그에 따른 온도 이전
- **선택한 면으로 재지정** 한 번

실행 취소와 다시 실행 버튼은 되돌리거나 다시 적용할 단계의 이름을 보여 줍니다(예: *실행 취소: 옆면 나누기*). 영어 화면에서는 영어 이름을 보여 줍니다. CAD 작업기가 편집한 문서를 다시 만든 뒤에만 단계를 기록합니다. 작업기가 편집을 거부하면 문서, 실행 취소 이력, 선택한 면이 그대로 남습니다. 거부 내용은 메시지에 표시되고, 고정된 거부 코드는 패널의 `data-code` 속성에 남습니다. 작업기가 편집을 받아들이면 메시지가 기록한 단계의 이름을 알려 줍니다(예: *전기 전도 스터디 추가: 적용했습니다.*).

실행 취소와 다시 실행은 이전 문서의 텍스트를 그대로 되살립니다. 그래서 실행 취소 뒤 저장하면 편집 전과 같은 바이트가 기록됩니다. 실행 취소 뒤 새로 편집하면 다시 실행할 단계는 사라집니다. 작업기의 응답에는 요청할 때의 문서 리비전이 붙습니다. 편집, 실행 취소, 다시 실행으로 문서가 바뀐 뒤 도착한 응답은 무시합니다. 이력은 브라우저 탭에만 있고 파일에 저장되지 않습니다. 파일을 열면 연 문서를 첫 항목으로 하는 새 이력이 시작됩니다. 이 규칙은 [버전 4 계약](cad_document_v4.md#7-편집-작업과-실행-취소)의 7절을 따르며, Studio가 여는 CAD 문서라면 버전과 관계없이 적용됩니다.

### 매개변수 CAD 편집(버전 5)

상태: 버전 5 편집기는 Studio에 들어 있으며 위에서 설명한 패널을 대신합니다([버전 5 계약](cad_document_v5.md) 13절).

버전 5 문서에서는 모델 트리에 **형상 트리**가 나옵니다. 명령이 순서대로 나오고, 스케치는 그것을 쓰는 형상 아래에, 아직 아무 형상도 쓰지 않는 스케치는 따로 한 줄로 나옵니다. 형상의 줄은 페이지 언어로 쓰고, id, 참조, 파일 이름, 숫자는 그대로 둡니다(*repair4 · 수리 body3 · 틈 0.00188 mm까지*, 영어로는 *repair4 · repair body3 · gaps up to 0.00188 mm*). 스케치 줄의 평면은 그대로 씁니다. 아래의 동작은 각각 **실행 취소** 한 단계이며 영어와 한국어 이름을 가집니다. 작업기가 편집을 거부하면 문서, 기록, 선택한 면이 그대로 남고, 마지막으로 유효한 모델이 화면에 남으며, 트리는 거부된 줄을 표시하고, 메시지는 거부의 경로로 형상이나 작업 평면을 페이지 언어로 알려 줍니다.

- **새 스케치 → 평면에 스케치**는 `XY`, `YZ`, `ZX`나 작업 평면에 빈 스케치를 만듭니다. **면에 스케치**는 3D 보기에서 다음에 클릭한 면에 바깥 법선 방향 **간격**(음수는 재료 안쪽)만큼 띄운 스케치를 만듭니다. Esc로 취소합니다. 평면인 돌출 끝면과 선의 옆면, 360도 미만 회전의 끝면, 막힌 구멍의 바닥면만 스케치를 놓을 수 있습니다. 다른 면은 아무것도 쓰기 전에 거부되고(`CAD_PLANE_FACE`), 이름이 하나로 정해지지 않은 면도 거부됩니다(`CAD_REF_UNRESOLVED`). 면 위 평면의 좌표계는 그 면을 만든 형상에서 가져오므로, 치수가 바뀌면 스케치도 면을 따라 움직입니다.
- 스케처는 평면 원점에 스케치 x(빨강)와 y(초록)를 그리고 모델 방향을 적습니다. 예: *sketch x → +X, sketch y → −Y, normal −Z*. 돌출의 시작면이나 회전의 끝면에서는 스케치 y가 바탕 스케치의 y와 반대이며, 스케처가 이를 글로 알려 줍니다.
- **선**, **원**, **호**, **점**은 클릭으로 그립니다(호는 시작점에서 끝점까지 반시계 방향이며, Esc로 그리던 곡선을 취소합니다). 기존 점, 선의 중점, 곡선 가까이 클릭하면 그곳에 맞춰지고 같은 단계에서 해당 구속을 씁니다. 각각 `coincident`(새 점과), `midpoint`, `point_on`입니다. 수평이나 수직에 가깝게 그린 선에는 그 구속이 붙습니다. 그 밖에는 격자에 맞춰지며 좌표만 정합니다. 드러나지 않는 구속은 저장하지 않습니다.
- **선택**으로 곡선을 고른 뒤 **보조선 켜기/끄기**로 윤곽에서 빼거나(회전 축은 보조선입니다) **선택 항목 삭제**로 그 곡선과 구속, 그 곡선만 쓰던 점을 지웁니다.
- 캔버스 아래에는 스케치의 구속이 **삭제** 버튼과 함께 나옵니다. 치수(`length`, `coordinate`, `distance`, `radius`, `diameter`, `angle`)는 그 자리에서 고치고 **치수 적용** 한 번으로 모두 씁니다. **구속 추가**로 계약의 모든 구속 종류를 더할 수 있습니다. 진단 줄은 작업기 응답만으로 씁니다. 남은 자유도, 아직 정해지지 않은 점과 곡선(파란색으로 그림), 충돌하거나 중복된 구속의 ID를 알려 줍니다. 형상은 충돌이나 중복 없이 완전히 구속된 스케치만 쓸 수 있으며, 그렇지 않으면 거부 메시지가 같은 진단을 보여 줍니다.
- 열린 스케치 아래의 **형상 추가**는 돌출이나 회전(연산 `new`, `join`, `cut`, `intersect`)을, 점만 있는 스케치에는 구멍(지름, 깊이 또는 **관통**)을 더합니다. 각 형상의 매개변수는 그 줄에서 고치고 **적용**합니다. **위로**와 **아래로**는 순서를 옮기고, **삭제**는 형상과 그 스케치를 지웁니다. 명령이 자신이 참조하는 것보다 앞에 오게 되는 이동은 거부되고(`CAD_FEATURE_ORDER`), 뒤의 명령이나 작업 평면이 참조하는 형상의 삭제도 거부됩니다(`CAD_FEATURE_IN_USE`, 참조하는 쪽을 알려 주므로 사슬의 끝부터 지웁니다). **바디 결합**은 두 바디를 합치거나 빼거나 교차합니다.
- **면 밀기/당기기**에서 돌출의 끝면을 끌면 그 깊이가 바뀌고(빼기로 만든 포켓의 바닥면도 마찬가지), 직사각형 옆면을 끌면 버전 4처럼 그 옆면을 정하는 길이 하나가 바뀝니다. 그 밖의 면은 끌 수 없으며, 메시지가 대신 고칠 치수를 알려 줍니다. 예: 원기둥 옆면은 *sketch1 dia*, 회전 끝면은 *revolve2 angle*. 끄는 도중 Esc를 누르면 아무것도 기록하지 않습니다.

브라우저 검사 `tools/studio_browser/cad_browser.mjs`는 CAD 작업기가 있는 Studio에서 Chromium으로 키보드만 쓰는 조건 편집, 3D 캔버스, 스케처와 트리를 확인합니다.

### 재료, 경계면, 조건(버전 6)

상태: 이 패널은 Studio에 들어와 있습니다. 버전 6 읽기, 물리 편집 연산, 프로토콜 5 작업기가 Studio에 들어온 뒤 버전 6 문서에 나타납니다([버전 6 계약](cad_document_v6.md) 12절 참고). 연산이 없으면 문서를 읽기 전용으로 보여 줍니다.

버전 6 문서에서는 검사기의 면 목록 아래에 다음 절이 더해집니다. 모든 편집은 영어와 한국어 이름이 붙은 **실행 취소** 한 단계입니다. 거부된 편집은 아무것도 바꾸지 않고, 절 아래의 안내가 거부 내용을 페이지 언어로 알려 줍니다. 메시지는 *하지 않음: 바디 1개의 열원 설정.*처럼 거부된 편집을 먼저 들어, 양식에 입력한 값이 말없이 사라지지 않게 합니다.

- **재료**는 각 재료의 이름과 열전도율(W/(m·K))을 보여 주고, 그 자리에서 고친 뒤 **적용**합니다. 그 재료를 쓰는 바디도 보여 줍니다. **재료 추가**는 이름과 열전도율을 받습니다. **라이브러리에서**는 physmat 재료로 둘을 채우고, 함께 넣는 다른 값을 그 값이 가리키는 온도와 함께 보여 주며, 출처는 **출처:** 아래 접혀 있다가 누르면 펼쳐집니다. 옆의 **aluminum 추가**(재료 이름)는 **재료 추가**처럼 그 재료를 한 번에 넣습니다. 온도 식(Al과 Cu는 Hust와 Lankford)에서 나온 값은 입력한 온도에서 계산합니다. 기본은 300 K이고 1 K에서 3000 K 사이입니다. 고정값은 출처에 적힌 온도를 따르고, 적힌 온도가 없으면 없다고 알려 줍니다. physmat에 있는 것만 씁니다. 먼저 광학·전기 라이브러리(SiO2 … Al)가, 이어서 열·기계 상수(copper, aluminum, aluminum_6061_t6, structural_steel, dry_air 등)가 나오며 값마다 제 출처가 붙습니다. `aluminum`에는 `Al`에 없는 영률, 푸아송 비, 열팽창 계수가 있습니다. physmat에 없는 성질은 이름을 알려 주고 비워 두며, 넣을 곳(**재료 추가** 뒤 **재료** 목록의 그 재료 줄)을 알려 줍니다. 영률이나 푸아송 비가 그 가운데 있으면 구조 스터디에는 둘 다 필요하다고 덧붙입니다. 문서 버전에 항목이 없는 성질은 넣지 않습니다. physmat에 열전도율이 없는 재료는 고를 수 없습니다(`standard_air`에는 밀도만 있음. `dry_air`는 고를 수 있음). 문서에는 숫자만 남고 출처는 남지 않습니다. 목록은 `GET /api/model3d/cad/materials?temperature_k=300`에서 옵니다. 바디가 쓰는 재료의 **삭제**는 거부됩니다(`CAD_FEATURE_IN_USE`, 바디 이름을 알려 줌). 먼저 그 바디에 다른 재료를 주세요. 재료나 모델의 이름을 바꿔도 결과는 현재 결과로 남습니다.
- **바디**는 모델의 바디와 그 재료, 열원 밀도(W/m³), 메시 크기를 보여 줍니다. 바디를 체크하고 **고른 바디에 설정**을 누르면 재료(또는 없음), 열원 밀도, 메시 크기를 주거나 메시 크기를 지웁니다. 채운 칸만 바뀝니다. 재료가 없는 바디는 표시되고, 모든 바디에 재료가 있을 때까지 **정상 열해석 실행**은 꺼져 있습니다(`CAD_MATERIAL_MISSING`). 형상 편집으로 바디가 없어지면 그 설정도 지워지고 안내가 그 설정을 알려 줍니다. **실행 취소**로 되돌릴 수 있습니다.
- **맞닿은 바디**는 작업기가 맞닿았다고 알린 바디 쌍과 접촉 면적을 보여 줍니다. 각 쌍은 **접합**(열이 통함) 또는 **분리**(열이 통하지 않음)이며, 버전 17 모델에서는 **접촉**일 수도 있습니다. 접촉인 두 바디는 구조 스터디에서 맞닿은 곳에서 서로 누르고, 마찰 없이 미끄러지며, 하중이 떼어 놓는 곳에서는 떨어집니다(다른 스터디 종류가 그런 쌍을 어떻게 다루는지는 실행 전에 알려 줍니다. [아래](#마찰-없는-접촉버전-17) 참고). 기본값은 접합이며 파일에 쓰지 않습니다. 작업기가 접촉을 계산하지 못한 쌍은 *접촉 알 수 없음*으로 보입니다. 상태는 그대로 고를 수 있고, 그 모델의 메시 생성은 `contact` 사유로 거부됩니다. 닿지 않은 채 가깝게 마주 보는 두 바디는 메시 생성과 정상 열해석 전에 `gap` 사유로 거부됩니다(서버의 8단계 시제품). 메시지는 두 바디, 틈, 이 메시 크기에서의 한계, 두 면과 그 면적을 알려 주고, 면이 닿도록 틈을 없애거나 목표 요소 크기를 쓰인 메시 크기 × 틈 ÷ 한계(지금 한계로는 틈의 열 배)보다 작게 하라고 제안합니다. 옆의 **두 면 선택**은 두 면을 면 목록에서 선택합니다. 저장된 분리 또는 접촉 쌍의 바디가 더 이상 맞닿지 않으면 효과 없이 목록에 남습니다. 메시가 거칠어 분리 쌍을 맞닿은 면적의 10 %를 넘게 떼어 놓지 못하면(그곳의 삼각형이 접합된 이웃을 거쳐 두 바디에 붙어 있으면) 실행은 그대로 끝나고, 결과가 그 쌍과 몫을 적은 알림으로 알려 줍니다. 그곳에서 두 바디는 그 실행에서 떨어져 있지 않으며, 맞닿은 면의 메시 크기를 줄이면 떨어집니다([버전 17 16절](cad_document_v17.md)). 정상 열해석 실행과 과도 열, 전기, 줄, 구조, 열-구조, 고유 진동수 스터디 모두 그렇습니다.
- **고른 면의 조건**은 보기나 면 목록에서 고른 면에 종류를 적용합니다. **고정 온도**(K), **대류**(열전달 계수 W/(m²·K)와 주변 온도 K), 입체로 들어가는 **열유속**(W/m²), **메시 크기**(문서 단위)입니다. 한 면에는 열 조건이 하나, 메시 크기가 하나까지 있습니다. 고른 면에 같은 범주의 다른 종류가 이미 있으면, **바꾸기**를 체크하지 않은 한 Studio가 그 조건을 알려 줍니다(`CAD_CONDITION_OVERLAP`). 바꾸기는 한 단계로 면을 새 조건으로 옮기고, 안내가 면이 빠져나온 조건을 알려 줍니다. **고른 면을 열 조건에서 빼기**와 **…메시 크기에서 빼기**는 한 범주에만 작용합니다. 완전히 덮인 면에 열 종류를 적용하면 아무것도 쓰기 전에 거부됩니다(`CAD_CONDITION_INTERFACE`).
- **덮인 면**은 맞닿은 바디가 완전히 덮어 열 조건을 둘 수 없는 면과, 일부 덮인 면을 드러난 면적과 함께 보여 줍니다. *접촉 알 수 없음* 쌍의 바디 면은 *덮임 알 수 없음*으로 보입니다.
- **결과**는 현재 모델의 실행을 보여 줍니다. 면마다(바디와 면 목록의 이름으로, 예: *body6 · 외곽 영역 · z 위*, 참조는 칸의 제목으로) 모델 밖으로 나가는 열유량과 종류와 ID로 적은 그 조건(*대류 (bc8)*; 조건이 있는 면 먼저, 단열 면은 한 줄로 묶어 그 수와 합한 열유량을 보이고(*단열 면 135개 · 단열 · 0 W*), 하나하나는 표 아래 접힌 목록(*단열 면 135개*)에 있음), 열 조건마다 종류·값·열유량, 맞닿은 쌍마다 첫 바디에서 둘째 바디로 가는 열유량·상태·접촉 면적·평균 열유속, 바디마다 발생 열·부피·온도 범위, 그리고 수지입니다. 메시가 삼각형을 하나도 주지 않은 면(NIST FTC-11의 면 1227처럼 아주 작은 면)은 0 W로 나오고 그려지지 않습니다. 그런 면의 열유량이나 전류가 정확히 0일 때만 기록을 읽습니다([버전 16 11절](cad_document_v16.md)). 그런 면에 건 조건은 메시를 만든 뒤 풀기 전에 면과 조건을 밝혀 거부되며(*조건 bc6의 면 …이(가) 볼륨 메시에서 삼각형을 하나도 받지 못해, 그 조건은 아무것에도 작용하지 않습니다. 그 면을 조건에서 빼거나, 더 작은 크기로 메시를 만드세요.*), 그 면을 고르는 버튼이 함께 나옵니다. 문서가 모델과 재료 이름을 빼고 현재 문서와 같고 실행 설정이 보이는 설정과 같으면 현재 결과입니다. 스터디의 실행은 그 대신 스터디가 정한 메시와 비교합니다. 스터디의 메시 항목이고, 스터디가 비워 둔 항목은 보이는 설정입니다([버전 15 5절](cad_document_v15.md)). 메시가 여럿인 실행은 부분마다 비교합니다. 그래서 자기 메시를 가진 스터디는 **체적 메시**에 무엇이 보이든 현재 결과로 남고, 스터디의 메시나 스터디가 **체적 메시**에서 가져오는 설정을 바꾸면 *바뀐 것: 메시*와 함께 이전 실행으로 나옵니다. 스터디가 지워진 실행은 보이는 설정과 비교합니다. 다른 실행은 **이전 결과**에 바뀐 것(형상, 메시, 물리)과 함께 나열됩니다. **정상 열해석 실행** 옆의 **크기 추정**은 스터디 실행처럼, 스터디 없이 그 실행에 대한 추정을 묻습니다. 사면체와 절점, 메모리와 시간이 많아야 얼마인지를 한도와 함께 알립니다(*많아야 사면체 약 24,416개, 절점 8,546개, 191 MB, 6초(한도 사면체 600,000개, 8,192 MB, 900초). 실행이 늦게 거부되지 않도록 넉넉히 잡은 수치이며, 실제 실행은 대개 이보다 적게 듭니다.*). 보정된 추정이라 만든 메시보다 클 수 있으며, 실행이 메시 전에 낼 거부가 있으면 그 문장을 대신 보입니다. 정상 열해석 실행이 끝나면 메시지가 온도 범위와 함께 알립니다(*정상 열해석을 마쳤습니다: 결과 1. 300–610.383 K. …*). 패널은 유효숫자 여섯 자리로 씁니다. 온도장을 가진 실행(정상·과도 열, 줄 발열, 열-구조)에만 **온도장 보기**가 있습니다. 구조, 전기, 고유 진동수 실행은 보일 온도장이 없어 그 버튼이 없습니다. **온도장 보기**는 실행의 바깥 표면을 그래픽 보기에 실행 전체의 범위로 칠합니다. 위에는 장과 실행을 부르는 머리줄과 그 옆의 **모델 보기**(모델로 돌아감; 모델 트리와 리본은 그대로)가 있고, 색이 걸친 범위의 색 막대(파랑에서 빨강, 유효숫자 여섯)가 있습니다. 모델의 이전 형상에서 계산한 실행도 그 형상 위에 그리되 머리줄이 먼저 그렇다고 알립니다(*이 결과는 모델의 이전 형상에서 계산했습니다. …*). 형상은 같고 메시나 물리가 다른 실행은 무엇이 바뀌었는지 결과에 나온다고 알립니다. 바디가 여럿인 실행에서는 **보이는 바디**로 바디를 뺄 수 있고(예: 공기 영역), 그러면 남은 바디의 경계를 실행이 보관한 장에서 만들어 그 표면의 범위로 칠합니다. 실행을 처음 보일 때 둘러싼 영역의 바디는 빠진 채로 시작하므로, 부품을 둘러싼 공기 상자 대신 부품이 보입니다. 선택 아래 한 줄이 그렇다고 알리며, 체크하면 다시 보입니다. 뺀 바디는 그래픽 보기의 모든 결과에 하나의 선택입니다. 정상 열 온도장에서 뺀 바디는 그 바디를 지닌 실행의 스터디·구조 지도에서도 빠지고, 그 바디가 없는 실행은 이를 무시합니다. 모델 보기도 같은 선택을 씁니다. 바디가 둘 이상이면 CAD 입체(또는 메시 표면) 위의 **보이는 바디**가 거기와 모든 결과에서 바디를 숨기고, 결과에서 숨긴 바디는 모델 보기에서도 숨겨지며, 모든 바디를 숨기면 보기가 그렇다고 알립니다. 범례가 어느 범위를 쓰는지와 실행 전체의 범위를 함께 적습니다.
- **메시가 조건에 준 양**(버전 16 16절). 둥근 면은 그 안쪽의 평평한 삼각형으로 메시되므로, 면적당 준 열유속이나 압력,
  대류의 면적, 부피당 준 열원은 모두 합해 요청보다 작아집니다. 실행에서 메시가 준 양이 요청한 양과 1 % 넘게 다르면 결과가
  실행 아래에 알립니다. 예: *bc2(열유속): 0.3142 W 중 0.2828 W가 들어감: 둥근 면이 다각형으로 메시됨. 차이는 −10.0 %이며, 메시의
  곡선 허용 오차를 줄이면 줄어듭니다.* 줄마다 차이의 퍼센트와 그 해결책을 적습니다. 대류의 메시
  면적, 평면에 작용하는 압력의 힘, 바디의 발생 열도 알립니다. 요청보다 많이 들어갈 수도 있습니다. 구멍의 둥근 변은 원 안쪽의
  다각형으로 메시되므로 구멍 둘레의 면이나 구멍이 있는 바디가 더 커질 수 있고, 그러면 줄이 *…보다 많은*과 그 까닭을 씁니다.
  1 % 안의 양과, 맞닿은 바디가 얼마나 덮는지 모르는 면은
  알리지 않습니다. 양은 끝난 실행과 함께 옵니다. 세션 파일에서 연 실행은 서버에 한 번 묻습니다(`POST
  /api/model3d/cad/amounts`). 스터디 실행도 같은 줄을 보입니다.
  둥근 면의 압력은 합력으로도 셉니다. 메시가 미는 힘과, 정확한 면에서 뜻한 힘을 견줍니다. 둘이 다르면 그 압력의 줄
  다음에(둥근 면에만 걸린 압력이면 따로) 한 줄이 붙습니다. 예: *bc7(압력): 둥근 면에서 메시가 미는 합력은 412 N, 뜻한
  합력은 400 N이고 방향이 1.2° 틀어졌습니다. 두 힘의 차이는 15.2 N(뜻한 힘의 3.8 %)입니다. 메시의 곡선 허용 오차를
  줄이거나 곡선 요소를 쓰면 줄어듭니다.* 차이에는 방향이 바뀐 것도 들어가므로, 두 힘의 크기가 같아도 클 수 있습니다.
  차이는 뜻한 힘에 대한 몫으로 쓰고, 뜻한 힘이 작으면(미는 힘이 서로 상쇄되는 닫힌 둥근 면처럼) 압력×넓이에 대한 몫으로
  씁니다. 이미 곡선 요소로 푼 실행에는 곡선 허용 오차를 줄이는 길만 말합니다. 뜻한 힘을 모르면 아무것도 알리지 않습니다.

**체적 메시**에서 버전 6 문서는 선택 항목인 **곡선 허용오차**(mm, 양수이고 목표 요소 크기 이하)도 받습니다. 곡면이 정확한 곡면에서 벗어날 수 있는 거리의 상한입니다. **정상 열해석 실행**은 목표 크기와 허용오차만 보냅니다. 재료, 열원, 조건, 경계면 상태는 문서에서 옵니다.

**정상 열해석 실행의 요소 차수([버전 16 28절](cad_document_v16.md)).** **정상 열해석 실행** 옆의 **요소 차수**에서
기본값인 *1차 (선형 사면체)*나 *2차 (10절점 사면체)*를 고릅니다. 목표 크기처럼 실행의 설정이며 문서의 설정이 아닙니다.
스터디는 자기 차수를 씁니다. 모델에 부품을 둘러싼 공기(둘러싼 영역)가 있으면 그곳에 2차를 권하는 줄이 나옵니다. 2차에서는
그 줄이 2차가 하는 일과 하지 않는 일을 알립니다: *2차는 공기나 다른 열이 잘 통하지 않는 물질이 부품을 둘러쌀 때 부품의 온도를
훨씬 가깝게 맞춥니다. 부품만 있을 때는 거의 바뀌지 않습니다. 모든 온도를 범위 안에 두지는 않습니다: 성긴 대류 면에서는 주변
온도보다 낮은 값이 남을 수 있으며, 그 면에 더 촘촘한 메시를 주는 것이 해결책입니다. 1차보다 몇 배 오래 걸립니다.* 그러면
**크기 추정**이 그 차수로 실행을 추정하고 꼭짓점에 더하는 모서리 절점 수를 덧붙입니다.
메시 전에 Studio는 2차 열 실행의 메모리를 센 사면체의 1.2배로 추정하므로, 요소 한도 안의 모델은 기본 8 GB에서 메모리
때문에 거부되지 않습니다. 메시 뒤에는 메모리를 메시 자체로 확인합니다: 공기 상자 안의 모델은 셈의 약 2.7배까지 메시될 수
있어, 더 작은 메모리 한도에서는 메시 뒤에 실행이 거부될 수 있습니다. 2차로 한 실행은 그 줄에 *2차*라고 적히고,
다시 계산해도 차수를 지키며, 패널이 그 차수를 보일 때만 현재 결과입니다. 그 기록은 1차 메시를 지니고 모든 절점의 온도를
꼭짓점부터 담으며, 보이는 장은 꼭짓점의 것입니다. 반복 풀이가 받아들여지지 않고 직접 풀면 메모리 한도를 넘는 실행은
거부됩니다: *2차 미지수 …개의 열 방정식을 풀지 못했습니다. 반복 풀이(대각 전처리)는 받아들여지지 않았고, 직접 풀려면
메모리가 약 … MB 들어 한도 … MB를 넘습니다. 메시 크기를 키우거나 요소 차수를 1로 하세요.* 기준 스터디가 없는 스윕은
점마다 정상 열해석을 하므로 실행과 추정에 이 차수를 쓰고, 스터디 패널이 그것을 알립니다: *각 점은 정상 열해석의 요소 차수대로
2차 정상 열해석입니다.* 점들을 2차로 풀었으면 결과 목록의 그 카드에 *2차*라고 적힙니다. 1차로 두면 스윕은 전처럼 실행됩니다.
기준 스터디가 있는 스윕은 그 스터디의 차수를 그대로 씁니다.

### STEP 파일, 필렛, 면 편집(버전 7)

5a단계. [버전 7 계약](cad_document_v7.md)이 Studio가 STEP 파일을 읽고 보관하는 방법, 모서리 이름, 새 거부 문구를 정합니다. Studio와 CAD 작업기는 버전 7 문서를 읽고 고치며 현재 버전으로 저장합니다.

**파일 › CAD 파일 가져오기…와 파일 › 내보내기 › STEP 파일…** CAD 파일 가져오기는 고른 파일을 그대로 읽습니다. UTF-8이 아니거나 CR, LF, TAB 밖의 제어 문자가 있는 파일, 그리고 모델의 파일 합계를 10 MiB 넘게 만드는 파일은 아무것도 보내기 전에 거부합니다. 그다음 Studio는 파일의 솔리드를 읽기 순서대로 파일의 스키마(파일이 이름 뒤에 쓰는 수는 빼고 이름만), 작성 시스템, 요약 줄(예: "솔리드 2개 · 가져올 수 있음 1개 · 열림 1개(면 하나짜리 1개) · 이웃과 같은 곡면 위의 면 47개")과 함께 보여 줍니다. 행에서 수리나 받아들이기를 내놓는 솔리드는 그 선택 뒤에 가져올 수 있는 것으로 셉니다. 예: "솔리드 3개 · 가져올 수 있음 1개(1개는 수리하거나 읽은 그대로 받아들인 뒤) · …". 각 행은 제품 경로와 위치(두 번 놓인 부품은 두 행), 읽은 면 수(파일의 면 수와 다르면 함께)와 곡면 종류, 부피, 넓이, 정확한 외곽 상자의 크기(mm), 그리고 기호와 낱말로 된 솔리드 상태(*가져올 수 있음*, *가져올 때 복구*, *가져오지 못할 수 있음: 아직 해 보지 않은 수리가 필요함*, *열린 셸*, *가져올 수 없음*, *측정 안 됨*)를 보여 줍니다. 읽기 경고는 해당 솔리드나 부품 옆에(같은 문장의 경고는 몇 번 나왔는지와 모든 읽기 원문을 함께 한 번만) 영어와 한국어 문장으로, 막음·복구·확인·참고를 앞세워 보입니다: 복구가 필요한 솔리드, 더한 이음 모서리, 띠로 나눈 면, 면 하나짜리 열린 것(뺄 면), 이웃과 같은 곡면 위의 면(이 버전은 합치지 않음), 파일이 밝힌 넓이나 부피가 읽은 솔리드와 다른 부품(그 부품의 열린 면이 차이를 설명하면 그렇게 씀). Studio가 문장을 갖지 않은 경고는 읽기 원문(영어)으로 두고 그렇다고 밝힙니다. 목록이 시간이 없어 판정하지 못한 닫힌 솔리드(`"judged": false`, 버전 16 4.4절과 4.9절)는 그렇다고 알리고 *가져오기가 받아들일 수 있다고 보면 읽은 그대로 받아들이기*를 제안합니다. 목록이 그 솔리드에 대한 판정을 지키지 않았으므로 가져오기가 그것을 판정해, 받아들일 수 있으면 가져오고 아니면 이유와 함께 거부합니다. 그 상자 없이는 고를 수 없습니다. 목록이 판정했는데 수리도 받아들이기도 제안하지 않는 솔리드는 전처럼 수리가 필요하다고 보입니다. 닫히지 않은 솔리드는 부피 없이 이유와 함께 보이고 고를 수 없습니다. 닫혀 있어도 가져오기를 막는 알림(파일에 적혔지만 작업기가 읽을 수 없는 길이 단위)이 있는 솔리드는 *가져올 수 없음*으로 보이고 역시 고를 수 없습니다. 작업기가 계약 버전 16의 구조화된 경고(`issues`)를 주면 Studio는 코드(읽지 못함, 거부됨, 곡면으로 가져옴, 면 빠짐, 열린 바디, 보이지 않는 면, 수리 필요, 복구됨, 파일 알림)로 문구를 만들고, 두 번 이상 나온 경고에는 횟수를 붙이며, 읽기의 영어 원문은 옆의 **파일 읽기의 원문(영어)**에 둡니다. `repaired` 경고가 있는 솔리드는 *가져올 때 복구*입니다. 닫히지 않은 항목은 파일이 준 것이 무엇인지 알려 줍니다. *곡면 모델*(솔리드 없이 선언된 면 묶음: 부품을 솔리드로 내보내세요)이거나, 자유 모서리 수와 그 고리, 가장 큰 틈을 함께 보이는 *열린 솔리드*입니다. 작업기가 꿰매면 닫힐 틈을 추정하면(수리의 한계인 1 mm 이하) 그것이 추정임을 함께 적습니다: "꿰매기 틈 약 0.05 mm로 닫힐 것으로 보입니다(추정). 닫히지 않으면 가져오기가 거부됩니다." 요약 줄은 열린 항목을 곡면 모델과 열린 솔리드로 세고, 열린 항목을 가져오려다 거부될 때도 같은 문구를 씁니다. 솔리드의 인스턴스 이름, 색, 레이어, 파일에서 숨겨졌는지는 이름 아래에 보이며, 보기 전용입니다. 한계: `not_imported`, `refused`, `faces_not_shown` 코드의 문구는 합성 목록으로만 확인했습니다. 시험 자료의 어느 파일도 이 코드를 내지 않습니다. 커널 검사를 통과하지 못한 솔리드는 부피와 넓이를 *불확실(수리 필요)*로 보이며, Studio는 이 값을 어디에도 쓰지 않습니다(바꾼 파일의 솔리드를 맞출 때도). 이런 솔리드의 상태는 *가져오지 못할 수 있음: 아직 해 보지 않은 수리가 필요함*이고, 요약 줄에서도 가져오지 못할 수 있는 것으로 세며 가져올 수 있거나 가져올 때 복구된 것으로 세지 않습니다(그대로 가져오면 가져오기의 작은 복구로 통과하지 못해 거부될 수 있음). 그 거부는 파일 이름을 들고, IGES 파일이면 원래 CAD 프로그램에서 부품을 STEP으로 저장해 가져오라고 합니다. STEP 파일은 대개 면이 어떻게 이어지는지를 더 자세히 담기 때문입니다. 가져오기가 고치는 내용은 알림에 남습니다. 솔리드에 수리가 필요하다는 읽기 경고가 있으면, 작업기가 측정을 따로 표시하지 않아도 똑같이 셉니다. *가져올 때 복구*는 읽는 도중 고쳐졌다고(극점에서 모서리를 나눔, 면을 뒤집음, 틈을 덮음) 읽기가 알린 솔리드에 씁니다. 같은 명령으로 IGES 파일(.igs, .iges)도 읽습니다. 서버는 파일 이름이 아니라 첫 줄로 IGES와 STEP을 가리고(계약 버전 16 3절·4.6절), 대화상자 제목은 *IGES 가져오기*가 되며 파일이 밝힌 길이 단위를 보입니다(길이는 mm로 보임). 다듬은 곡면을 꿰매 만든 바디는 면 번호가 커널 번역의 번호라고 알립니다. 압축 ASCII·바이너리 IGES, 1이 아닌 모델 공간 축척, 대칭하거나 축척하는 배치는 문장으로 거절합니다. 고른 솔리드마다 바디 하나가 되고, 파일과 모든 가져오기가 **실행 취소** 한 단계입니다. CAD 부품이 열려 있으면 그 부품에 바디를 더하고(열린 조립체에는 조립체 아래 *조립체에 파일 더하기* 참조), 열려 있지 않으면 파일 이름(확장자 제외)으로 mm 단위의 새 모델을 엽니다. 내보내기 › STEP 파일은 열린 CAD 모델의 바디를 *모델 이름*.step(AP242, mm)으로 씁니다. 모델은 바뀌지 않으며, 풀리지 않은 조건이 있어도 모델이 다시 만들어지면 내보냅니다.

**조립체 트리가 있는 STEP 파일(계약 버전 16 4.2절).** 목록이 파일의 제품 트리를 주면 가져오기 대화상자가 여는 방법을 묻습니다. 기본값인 **고른 솔리드를 부품으로**는 고른 줄을 전처럼 한 부품으로 가져옵니다. **조립체로**는 요청 없이 파일의 부품마다 부품 정의 하나(그 솔리드를 부품 자신의 자리에서 한 번 읽음), 배치마다 파일의 위치를 가진 인스턴스 하나(각각 `fixed` 구속 하나로 고정)를 만들고, 파일은 한 번만 담아 새 모델로 엽니다. 이 선택은 부품 정의와 인스턴스를 몇 개 만들지 알립니다. 배치가 부품을 대칭하거나 축척할 때, 파일이 인스턴스 64개나 부품 정의 32개를 넘게 만들 때, 모델이 파일 내용을 빼고도 128 KiB를 넘을 때는 고를 수 없고 옆에 이유를 보입니다. 모델이 열려 있으면 선택이 달리 읽힙니다: 부품이면 *이 부품과 파일을 새 조립체로*, 조립체면 *파일의 부품을 이 조립체에 더하기*입니다(조립체 아래 *조립체에 파일 더하기* 참조). 조립체에 담기는 것과 확인할 것은 [조립체 STEP 안내](cad_assembly_step_guide.md)에 있습니다. 조립체의 파일은 **STEP 파일** 아래에 **교체…**와 함께 나옵니다. 그 파일을 읽는 모든 부품 정의에 걸친 한 단계이며 한 번에 되돌립니다. 인스턴스마다 경로의 이름(부모 부품 이름과 자기 이름)으로 새 파일에서 찾으므로 앞에 부품이 더해져도 어긋나지 않습니다. 옮기지 않았고 `fixed` 구속이 남아 있는 인스턴스는 새 파일의 위치를 받습니다(모델 크기의 1e-9, 회전 1e-12 안이면 옮기지 않은 것이므로 옮겼다 되돌린 것도 옮기지 않은 것). 옮겼거나 고정 구속을 없앤 인스턴스는 자기 위치를 지키고 목록 아래에 이름이 나옵니다. 새 파일이 더 이상 배치하지 않는 인스턴스는 있던 자리에 두고 파일과의 연결을 끊습니다. 새 파일에 없는 부품은 이전 내용을 자기 파일로 지키며, 역시 이름이 나옵니다. 한계: 새 파일에서 솔리드 개수가 바뀐 부품은 거부합니다(솔리드를 모양이 아니라 순서로 맞춤). 그때는 새 파일을 새 모델로 가져오세요.

**가져오기가 스스로 맞추는 것(계약 버전 16 4.11절).** 원뿔의 곡면이 꼭짓점 바로 앞에서 끝나거나 구의 극 꼭짓점이 극에서
살짝 벗어나서만 커널 검사를 통과하지 못하는 닫힌 솔리드는 가져오기가 바로잡아 유효한 솔리드로 엽니다. 대화상자의 행은
가져오기가 할 일을(*가져올 때 원뿔 면의 끝을 꼭짓점에 맞춥니다(16곳, 가장 크게 0.00000578 mm).*), 가져오기 알림은 한 일을
알립니다(*body3: 원뿔 면의 끝을 꼭짓점에 맞췄습니다(16곳, 가장 크게 0.00000578 mm).*). 구면은 *구면의 극점을
맞췄습니다(N곳, 가장 크게 X mm)*로 읽힙니다. 실제로 한 것만, 원뿔부터 알립니다. 솔리드의 다른 것은 바뀌지 않고 제안할 것도
없습니다: 그 솔리드는 거부되지도 넘겨지지도 않습니다. 대화상자에서 그 솔리드는 *가져올 수 있음*이고 가져올 수 있는 솔리드로
세며, 검사를 통과하지 못한 솔리드의 수리 문구는 없습니다. 부피와 넓이는 *가져온 뒤*로 적습니다: 목록은 바로잡기 전의 읽은
그대로를 재기 때문입니다. **읽은 그대로 받아들이기**로 가져오면 솔리드를 읽은 그대로 두고 이에
대해 말하지 않습니다.

**부피 확인(계약 버전 16 4.10절).** 닫힌 솔리드마다 커널의 부피를 표면 메시의 부피와 견줍니다. 둘의 차이가 표면 자체의
정확도로 설명되는 것보다 크면 대화상자의 행과 가져오기 알림이 얼마나, 왜 다른지만 알리고 아무것도 약속하지 않습니다. 예:
*body3의 부피는 틀릴 수 있습니다: 곡면으로는 1,015 mm³, 화면에 그린 모양으로는 1,000 mm³로 15 mm³(1.5 %) 차이 납니다. 파일의 곡면이
모서리와 정확히 맞지 않을 수 있습니다. 솔리드는 파일에 있는 그대로 엽니다.* 거부가 아니라 경고이며 아무것도 바꾸지
않습니다. 부피를 확인하지 못한 솔리드(부피가 없거나, 표면 메시가 없거나, 목록이 시간 한도에
걸린 경우)는 이유와 함께 *확인하지 못했다*고 알리고, 열린 솔리드는 제 줄이 이미 열려 있다고 알리므로 더 말하지 않습니다.

**커널의 엄격한 검사만 통과하지 못하는 솔리드(계약 버전 16 4.9절).** 목록이 닫힌 솔리드를 `acceptable`로 표시하면(해석용 형상을 바꾸지 않는 시험에서만 커널 검사를 통과하지 못하고, 부피가 한계 안에서 메시와 맞음) 그 행의 상태는 *엄격한 검사만 통과 못 함*이고, 확인 알림이 그 시험들을 문장으로 듭니다. 예: "모서리가 첫 꼭짓점에 조금 못 미칩니다(3곳); 모서리의 곡선이 거의 한 점으로 꺾입니다". 알림은 부피, 메시 부피, 차이 한계도 보입니다. 콜론 뒤의 메시지에는 값이 들어갈 수 있으므로, Studio는 시험을 클래스, 번호, 이름(레이블의 콜론 앞 부분)으로 맞춥니다. 커널이 출력한 그대로의 각 시험은 알림 아래 *파일 읽기의 원문(영어)*에 접혀 있으며, Studio에 문장이 없는 시험만 문장 안에 그대로 보입니다. 수리 제안도 시험의 이름과 번호를 그 아래 *파일 읽기의 원문(영어)*에 둡니다. 부피 칸에는 부피를 보이고 넓이는 *불확실*로 둡니다. 요약 줄은 이런 솔리드를 "커널의 엄격한 검사만 통과 못 함(받아들일 수 있음)"으로 셉니다. 이 행은 **읽은 그대로 받아들이기** 상자를 고르기 전에는 고를 수 없습니다. 고른 뒤에야 그 솔리드의 가져오기에 `"accept": "kernel_check"`가 붙으며, 버전 16 모델에서만 붙습니다. 파일의 다른 솔리드는 이 키 없이 가져옵니다. 모델 트리에서 다시 만들기가 받아들인 시험을 알린 가져오기는 ⚠ 줄로 이를 알리고, 모든 시험을 통과한 솔리드에는 줄이 없습니다. 이런 바디를 쓰는 모델의 실행 기록은 `accepted_bodies`를 가지며, 이 키는 기록의 마지막 키이며, Studio는 이름이 나온 바디마다 이 키로 가져온 경우에만(조립체에서는 부품의 인스턴스마다 `<instance>:<body>`) 이를 읽습니다. 그러면 실행 세부의 첫 줄이 경고입니다: "커널의 엄격한 검사를 통과하지 못했지만 가져왔습니다: 이 바디는 읽은 그대로 쓰였습니다. body3: … 이 시험들은 해석용 형상을 바꾸지 않지만, 해당 모서리와 면 가까이의 결과를 확인하세요." 받아들인 가져오기 뒤에 수리가 따르는 바디(NIST FTC-11처럼 가져오기가 둘을 함께 제안하는 파일이 있음)는 `accepted`를 지니며, 경고는 대신 검사를 통과하지 못했지만 가져온 뒤 수리했고 수리는 읽은 그대로의 바디에서 시작했다고 말합니다. 중앙 보기에서 그 지도의 머리줄도 같은 줄로 시작하며, 이 자리(`#cad-result-warnings`)는 결과가 어떻게 나왔는지에 대한 경고를 위해 둔 것입니다. 두 실행의 비교는 바디마다 한 번 알립니다. Studio가 키를 붙여 쓴 가져오기는 다시 만들어지고 실행됩니다. 서버는 목록을 스스로 씁니다: NIST FTC-11(AP242 2판)을 **읽은 그대로 받아들이기**로 가져와 정상 열해석을 풀면 결과가 이 경고로 시작하며, 검사마다 그 곳의 수를 말합니다. 한계: 그런 기록을 파일로 저장했다가 다시 여는 것은, 시험이 목록을 손으로 덧붙인 서버 기록으로만 시험했습니다.

**오래 걸리는 CAD 요청.** 파일의 솔리드 읽기, 모델 다시 만들기, STEP 파일 쓰기, 메시 생성은 요청 하나로 CAD 작업기를 기다리며, 큰 파일에서는 수십 초가 걸릴 수 있습니다. 약 1초 안에 답이 없으면 리본 아래 막대가 무엇을 하는지, 지금까지 걸린 초, 이 파일이나 모델에 작업기가 걸릴 수 있는 최대 시간(서버의 한도: 60 s에 파일 텍스트 MiB당 3 s, 메시는 면 준비에 같은 시간, 이어서 메시 생성에 180 s까지, 정상 열해석 실행은 메시의 한도에 이어 풀이에 180 s까지이므로 *정상 열해석 실행*도 "정상 열해석의 메시를 만들고 푸는 중… 12 s"와 그 한도를 보임)을 보입니다. 예: "pump.step 읽는 중… 12 s (CAD 작업기는 이 파일에 78 s까지 걸릴 수 있습니다)". **멈추기**는 요청을 끝냅니다. 서버가 그 요청의 CAD 작업기(메시는 메시 생성까지)를 끝내고, 아무것도 가져오지 않고, 파일을 쓰지 않으며, 모델과 실행 취소는 그대로이고, 메시지가 이를 알립니다("CAD 작업기를 멈췄습니다(4 s 뒤). 아무것도 가져오지 않았습니다."). 이 요청들은 `X-CAD-Task` 머리글에 id를 싣고, 멈추기는 `POST /api/model3d/cad/tasks/{id}/cancel`을 보냅니다. 이 경로는 작업기와 작업기가 시작한 프로세스를 함께 끝내고 `{"ok": true, "stopped": true, "method": …}`로 답하며(그 요청에 진행 중인 것이 없으면 `stopped`가 `false`), `method`는 시스템이 끝낸 방법을 밝힙니다: `process_group`(Linux, macOS), `process_tree`(Windows, `taskkill /T`), 둘 다 없는 시스템에서는 `process`로, 이때는 프로세스만 끝나고 그것이 시작한 것은 남을 수 있습니다, 멈춘 요청은 `reason` `cancelled`의 `CAD_WORKER`로 답하고 바로 슬롯을 비웁니다. 서버가 끝내지 못하면(이 경로가 없는 서버) 메시지는 작업기가 같은 한도까지 뒤에서 일을 마칠 수 있고 그동안 새 CAD 요청이 사용 중이라며 거부될 수 있다고 말합니다. 한도에 닿은 요청은 어떤 한도였는지(예: 78 s)와 해 볼 일을 알립니다. 면이 더 적은 단순한 부품으로 내보내거나, 솔리드를 파일 여러 개로 나눠 내보낸 뒤 하나씩 가져오세요. 작업기가 컴퓨터 메모리의 절반보다 많이 쓰는 요청도 끝나며, `reason` `memory`인 `CAD_WORKER`로 한도와 작업기가 쓴 메모리를 답합니다. 모델은 그대로입니다. 서버의 `OPENPHYSICS_CAD_WORKER_MEMORY_LIMIT_MB`로 한도를 MB 단위로 바꾸거나 `off`로 없앨 수 있습니다. 메시지는 한도를 알리고, 모델은 그대로이며 대신 무엇을 쓸지 말합니다: 인스턴스 수를 줄이거나 더 단순한 부품, 파일을 읽는 중이면 솔리드가 더 적거나 단순한 파일(*이 파일을 읽는 데 CAD 작업기에 메모리 한도 4,096 MB보다 많은 메모리가 필요해 멈췄습니다 …*). 설정 이름을 알리며, 같은 한도에 걸리므로 다시 해 보라고 하지 않습니다. 작업기 자신이 메시를 위해 곡면을 나누다 시간이 다 되었지만 형상은 이미 완성되어 보관된 때(`model_kept`)는 메시지가 그렇게 말합니다. 다시 시도하면 곡면에 쓸 시간이 더 있고, 다시 멈추면 메시 크기나 곡선 허용오차를 키우라고 합니다. 페이지는 받아들여진 최근 다시 만들기 세 번의 답을 요청 그대로 기억해 같은
요청에 그 답으로 답합니다. 미리보기 뒤의 적용, 옮길 조건이 없는 편집(전에는 같은 다시 만들기를 두 번 요청했습니다), 그 문서들로 돌아가는
실행 취소는 다시 만들기를 기다리지 않습니다. NIST STC-07에서 정리 미리보기 뒤의 적용은 약 23초짜리 다시 만들기를 두 번 했지만 이제는 하지
않습니다. 다시 만드는 동안에는 CAD 패널의 모든 컨트롤이 꺼지고, 재료 라이브러리에 *모델을 다시 만드는 중… 끝나면 라이브러리를 다시 쓸 수
있습니다.*라고 나옵니다.

**필렛, 모따기, 면 편집.** 버전 7 모델에서 검사기에 *필렛, 모따기, 면 편집*이 더해집니다. **필렛**이나 **모따기**를 고른 뒤 **모서리 고르기**를 누르고 3D 보기에서 모서리 근처를 클릭합니다. 고른 모서리는 빨간색으로 그려지고 두 면으로 나열됩니다. 다시 클릭하거나 **빼기**를 누르면 빠지고, Esc나 같은 버튼으로 고르기를 끝냅니다. Studio는 두 면에 모두 참조가 있는 모서리만 고르게 합니다. 이음선(양쪽이 같은 닫힌 면)이나 참조 없는 면 옆의 모서리는 고르지 않고, 어느 면에 참조가 없는지 안내합니다. **면 오프셋**과 **면 삭제**는 면 목록이나 보기에서 고른 면을 씁니다. **추가**는 고른 것들의 바디에 형상 하나를 만들며(두 바디에 걸치면 먼저 거부), 반지름이나 거리는 문서 단위이고 **실행 취소** 한 단계입니다. 형상 트리에서 가져오기는 파일, 솔리드, 배치를 보여 주고, 다시 만든 뒤에는 복구가 한 일도 보여 줍니다. 필렛, 모따기, 면 편집은 크기와 모서리나 면을 보여 줍니다. **적용**은 크기를 고치고, **빼기**는 모서리나 면 하나를 뺍니다(마지막 하나는 남음).

**면을 끌어 오프셋하기.** **면 밀기/당기기**에서 가져온 바디의 면, 필렛·모따기 면, 오프셋이 옮긴 면을 끌면, 놓을 때 그 면의 `offset_faces`가 생깁니다. 면은 바깥 법선을 따라 0.1 mm 단위로 움직입니다. 마지막 형상이 그 면 하나의 오프셋이면 그 거리를 고치고, 0에서 끝나면 그 형상을 지웁니다. Alt를 누르고 끌면 다른 이름 있는 면도 같습니다. 다른 면은 버전 5 끌기를 그대로 쓰고, 버전 5 끌기가 없는 면은 여전히 고칠 치수를 알려 줍니다.

**세션 파일 속 STEP 파일.** 문서나 실행에 STEP 파일이 있는 모델은 버전 3 model3d 세션으로 저장됩니다. 각 파일 텍스트를 맨 위 `texts` 표에 텍스트의 SHA-256을 키로 한 번만 담으며, 텍스트가 처음 나오는 순서(문서, 그다음 실행)를 따릅니다. 문서와 각 실행은 `text` 없는 파일 항목을 둡니다. 읽을 때 모든 텍스트를 되돌려 놓으므로 문서와 기록이 그대로 복원됩니다. 표에는 키가 자기 SHA-256인 텍스트만, 모두 쓰이는 것만, CAD 세션에만 있어야 하며, 아니면 파일을 거부합니다. 예를 들면 *The model3d session holds a file text that no document uses (SHA-256 …).*입니다. 브라우저 복구와 파일 › 저장의 16 MiB 크기 질문도 텍스트를 한 번씩만 셉니다. STEP 파일이 없는 세션은 이전과 바이트까지 같게 씁니다. 버전 7 이전의 Studio는 버전 3을 자기가 읽는 것보다 새 버전으로 보고 거부합니다.

**풀이 중 메모리.** 모든 풀이는 스터디 메모리 한도 안에서 돕니다. 한도는 컴퓨터 메모리의 4분의 3이거나, 서버의 설정
`OPENPHYSICS_CAD_MEMORY_LIMIT_MB`가 정한 값입니다([버전 16 31절](cad_document_v16.md#31-풀이의-메모리-한도)). 이 한도는 어떤 계를 분해할지 반복할지도 정하므로, 같은 모델이 작은
컴퓨터에서 더 오래 걸리거나 풀리지 않을 수 있습니다. 풀리면, 잰 2차 부품 다섯에서는 답이 반올림만큼만 달랐습니다. 풀이가 한도에 닿으면 실행을
멈추고 아무것도 저장하지 않으며, Studio는 한도와 풀이의 최고 메모리를 밝히고 메시 크기를 키우라고 권합니다.
훑기에서는 그 점만 거부합니다. 이 상한은 최선 노력입니다. 20 ms마다 검사하므로 빠르게 늘어나는 풀이는 멈추기
전에 최고치의 약 5분의 1까지 한도를 넘을 수 있습니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다. 거부에 CAD 커널 자체의 영어 문장이 있으면 로그와 자세히 보기에만 둡니다.

- **파일 검사.** 제어 문자가 CR, LF, TAB뿐인 UTF-8 텍스트가 아닌 파일은 요청 전에 거부합니다. Studio는 파일을 변환하지 않습니다. 모델의 파일 합계를 10 MiB 넘게 만드는 파일도 거부합니다.
- **가져오기.** 읽기가 만들 수 없는 가져오기는 이유를 말합니다. 읽을 수 없음, 솔리드 없음, 그 배치에 솔리드 없음, 닫히지 않은 솔리드(파일의 면 중 읽은 면 수와 함께), 복구로도 유효해지지 않는 솔리드(통과하지 못한 검사와 함께), 그리고 (버전 16) 솔리드와 모서리를 나눠 써서 솔리드를 만들 수 없게 하는 파일의 면(그런 모서리 수와 면 다섯 개까지, 파일을 쓴 CAD 프로그램에서 덧붙은 면을 지우라는 안내와 함께)입니다.
- **정리와 영역(버전 16).** 수리 뒤에도 바디가 열려 있으면 남은 자유 모서리 수와 가장 큰 틈을 알리고, 닫힐 틈에 대한 작업기의 추정값(추정이라고 표시)이나, 모서리가 짝을 이루지 않아 구멍에는 *빠진 면 덮기*가 필요하다는 것을 알립니다. 바디의 허용오차보다 큰 짧은 모서리·얇은 면 크기는 그 허용오차와 함께 거부됩니다. 작은 형상 지우기가 한 번에 지울 수 있는 것보다 많은 면을 지우거나, 커널이 메우지 못하는 자리를 남기거나(그 묶음을 알림), 바디를 나누게 되면 묶음을 남기거나 크기를 줄이라고 알립니다. 둘러쌀 바디가 없는 둘러싼 영역과, 빈 공간이 없거나 그 번호의 빈 공간이 없는 바디의 빈 공간도 그렇게 알립니다. (0, 1] mm 밖의 꿰매기 틈, 양수가 아닌 형상 크기, 0~1,000,000 mm 밖의 여백은 해당 항목을 밝혀 거부합니다.
- **필렛.** 들어가지 않는 필렛은 들어가는 가장 큰 반지름을 문서 단위로 권합니다.
- **모서리.** 두 면이 모서리를 공유하지 않거나 서로 떨어진 여러 사슬에서 만나는 모서리는 모서리와 그 형상을 이름합니다. 예를 들면 *fillet4의 모서리 e5*입니다.

### 셸, 패턴, 구배(버전 8)

5b단계. [버전 8 계약](cad_document_v8.md)이 셸·패턴·구배 형상, 패턴 복사본과 안쪽 벽의 참조, 새 거부를 정합니다. Studio와 CAD 작업기는 버전 8 문서를 읽고 고치며 현재 버전으로 저장합니다.

**셸, 패턴, 구배.** 버전 8 모델에서 검사기에 *셸, 패턴, 구배*가 더해집니다. **셸**은 고른 면이 있는 바디를 벽 두께만큼 안쪽으로 비우고 그 면을 열어 둡니다. **구배**는 고른 면을 중립 평면(기본 평면이나 작업 평면)을 중심으로 각도만큼 기울입니다. 당기는 방향은 그 평면의 법선이며 **당기는 방향 반대로**로 뒤집습니다. **패턴**은 한 바디에서 고른 형상을 반복합니다. 합치기·빼기·교차 돌출과 회전, 구멍만 고를 수 있습니다. 직선 패턴은 방향과 간격, 원형 패턴은 축과 각도를 받고, 둘 다 원본을 포함한 개수를 받습니다. 대칭은 평면을 받습니다. 대칭 평면이나 중립 평면에서 **고른 면 쓰기**를 누르면 그 면 위의 새 작업 평면을 고를 수 있고, 작업 평면과 형상이 실행 취소 한 단계로 함께 더해집니다. 방향이나 축은 평면과 그 x·y·법선 축이거나 고른 면입니다. 패턴 복사본의 면, 셸의 안쪽 벽, 구배를 준 면은 요청 전에 거부하며, 모델의 형상 복사본이 256개를 넘게 되는 패턴도 그렇습니다. **미리보기**는 후보를 다시 만들어 3D 보기에 보여 주고, 복사본이나 안쪽 벽을 밝히며 면 수와 부피에 *미리보기*를 붙이고, 보기 위에 *적용하기 전에는 기록하지 않습니다*를 띄웁니다. **적용**은 실행 취소 한 단계로 기록하고 **취소**는 모델로 돌아갑니다. **추가**는 미리보기 없이 기록합니다. 형상 트리의 셸·패턴·구배 행은 필드를 보여 주며 바디와 종류 밖의 필드를 고칠 수 있고, **미리보기**로 먼저 볼 수 있습니다. **빼기**는 열린 면, 구배 면, 반복할 형상을 하나 뺍니다(마지막 하나는 남습니다).

**복사본과 안쪽 벽 끌기.** **면 밀기/당기기**에서 패턴 복사본의 면이나 셸의 안쪽 벽은 Alt를 눌러도 끌리지 않습니다. 대신 안내문이 그 면이 따르는 치수(패턴의 간격이나 각도, 대칭 평면, 셸의 벽 두께)와 그것을 고치는 형상 트리의 행을 알려 줍니다. 구배를 준 면은 원래 면의 끌기를 그대로 씁니다. 구배 각도는 그 행에서 고칩니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다. CAD 커널 자체의 영어 문장은 로그와 자세히 보기에만 둡니다.

- **셸.** 바디에 비해 너무 두꺼운 벽은 크기 없이 그렇다고만 말합니다. 작업기가 맞는 두께를 찾지 않기 때문입니다. 커널이 오프셋하지 못한 셸은 작업기가 알려 줄 때 관련 면을 이름합니다.
- **패턴.** 패턴이 반복할 수 없는 형상은 이유를 말합니다. 합치기·빼기·교차 돌출이나 회전, 구멍이 아니거나, 편집으로 새 바디를 만들거나 다른 바디로 옮기게 되는 경우입니다. 모델의 형상 복사본이 256개를 넘으면 합계를 알려 줍니다. 실패한 복사본은 번호와 형상으로 이름합니다. 예를 들면 *extrude10의 복사본 3*입니다.
- **구배.** 당기는 방향과 나란하지 않은 면이나 중립 평면에 닿지 않는 면을 이름합니다.
- **방향과 평면.** 패턴 복사본의 면, 셸의 안쪽 벽, 구배를 준 면은 이 버전에서 방향·축·작업 평면이 될 수 없고, 거부는 셋 중 무엇인지 말합니다. **면에 스케치**는 이런 면을 작업기에 묻기 전에 거부합니다. Studio는 ID 모양이 아니라 참조가 가리키는 명령으로 이 면들을 가립니다.

### 스윕과 로프트(버전 9)

5c단계. [버전 9 계약](cad_document_v9.md)이 경로 스케치나 나선을 따르는 스윕, 닫힌 단면을 잇는 로프트, 그 면들의 참조, 새 거부를 정합니다. Studio와 CAD 작업기는 버전 9를 읽고 고치고 저장합니다.

**스윕과 로프트.** 버전 9 모델에서 검사기에 *스윕과 로프트*가 더해집니다. 스윕은 단면 스케치와 경로를 받습니다. 단면 스케치는 닫힌 윤곽이 있고 어떤 형상도 쓰지 않는 스케치입니다. 경로는 경로 스케치(닫힌 윤곽이 없는 빈 스케치로, 서로 접하는 선과 원호를 한 줄로 그린 것)이거나 나선입니다. 나선은 축(평면과 그 축 하나, 또는 고른 면), 피치, 회전 수(20까지), 방향(오른나사·왼나사)으로 정합니다. 단면은 그려진 자리에서 쓸려 나가며, 단면 평면은 그 평면 위의 경로 끝에서 경로에 수직이어야 합니다. 로프트는 닫힌 윤곽 하나씩인 단면 스케치를 2~16개 받으며, 차례로 더하고 위아래로 옮깁니다. 로프트가 직선 벽(ruled, 단면 2개)인지 매끈한 면(3개 이상)인지는 단면 수가 정하고 Studio는 그것을 보여 줍니다. 둘 다 연산을 받고, 새 바디가 아니면 바디도 받습니다. **미리보기**와 **추가**는 셸·패턴·구배와 같으며, 미리보기에서 새 형상의 면을 밝힙니다. 형상 트리의 스윕·로프트 행은 쓰는 스케치를 모두 역할(단면, 경로, 차례대로의 단면)과 **스케치 편집**과 함께 보여 줍니다. 나선의 피치·회전 수·방향·축 반대는 그 행에서 고치고, 로프트의 단면은 그 행에서 순서를 바꾸거나 뺍니다(두 개는 남습니다). 바꾸기 전에 미리 볼 수 있습니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다. CAD 커널 자체의 영어 문장은 로그와 자세히 보기에만 둡니다.

- **경로.** 선과 원호로 이어진 열린 한 줄이 아닌 경로 스케치는 이유(비어 있음, 원, 한 점에서 곡선 셋, 닫힘, 여러 줄)와 해당 점이나 곡선을 알려 줍니다. 접하지 않는 두 경로 곡선은 그 점과 사잇각을 알려 줍니다.
- **단면과 나선.** 단면 평면이 경로의 어느 끝도 품지 않거나 시작점에서 경로에 수직이 아니면(각도와 함께) 거부하고, 두 끝이 모두 평면 위에 있으면서 두 끝 모두에서 수직이면 시작점을 정할 수 없어 거부합니다. Studio는 단면을 옮기지 않습니다. 회전이 겹치는 나선은 피치와 축 방향 단면 크기를 문서 단위로 알려 주고, 입체가 접히는 굽힘은 굽힘 반지름과 단면이 중심 쪽으로 뻗는 거리를 알려 줍니다.
- **로프트.** 닫힌 윤곽이 없거나, 여럿이거나, 하나가 다른 하나를 둘러싼 단면 스케치는 그 스케치를 이름합니다. 차례가 맞지 않는 단면도 그렇다고 거부합니다.
- **메시.** 메시 시간이 너무 길거나 요소 한도를 넘는 모델은 추정값과 한도를 알려 줍니다: 패턴을 적용한 뒤 나눌 곡면 수와 400, 또는 사면체 수와 요소 한도. 곡면에 15도보다 작은 표면 삼각형이 있으면 그 면과 가장 작은 각을 알려 줍니다.
- **끌기.** **면 밀기/당기기**에서 스윕·로프트의 면은 끌리지 않습니다. 대신 안내문이 고칠 곳을 알려 줍니다. 단면과 경로 스케치(나선이면 그 행의 피치와 회전 수), 로프트의 단면 차례, 끝면이면 그 면이 놓인 단면 하나입니다.
- **평면과 방향.** 스윕·로프트의 벽과 스윕의 끝면에는 작업 평면을 놓거나 방향을 줄 수 없고, **면에 스케치**는 이런 면을 작업기에 묻기 전에 거부합니다. 스윕의 시작면과 로프트의 끝면들은 쓸 수 있습니다.

### 과도 열, 전기 전도, 줄 발열(버전 10)

상태: Studio에 들어 있음(6a단계). [버전 10 계약](cad_document_v10.md)은 재료의 밀도·비열·전기 전도율, 면의 전기 조건, 문서에 담는 스터디(과도 열, 정상 전기 전도, 줄 발열)를 더하며, 각 스터디는 Studio가 따라가고 취소할 수 있는 작업으로 실행합니다.

**스터디.** 버전 10 모델에서 검사기에 모델과 함께 저장되는 *스터디*가 더해집니다. **스터디 추가**는 과도 열, 전기 전도, 줄 발열 스터디를 만듭니다. 하나를 골라 이름과 종류를 바꾸고, 과도 스터디(또는 *시간에 따라*를 고른 줄 발열 스터디)이면 초기 온도, 끝 시각, 시간 단계 수(10,000까지), 장을 저장하는 간격(저장 시각 201개까지)을 정합니다. 종류를 바꾸면 새 종류가 받지 않는 필드는 빠지지만, 패널이 세션 동안 보관하므로 되돌리면 다시 나옵니다. 바꿀 때마다 실행 취소 한 단계입니다. 아직 적용하지 않은 입력은 패널을 다시 그려도(메시를 만들거나, 실행이 끝나거나, 다른 스터디를 골랐다 돌아와도) 양식에 남고, **적용**이 아직 쓰지 않았다는 안내가 붙습니다. 되돌리기나 다른 편집이 그 스터디를 바꾸면 그 입력은 버려지고 패널이 그렇다고 알립니다. 모델에 메시가 있으면 과도 실행이 저장할 온도 값의 개수를 알려 주고, 기록 한도를 넘으면 들어가는 가장 작은 저장 간격을 알려 줍니다. 정상 열해석은 지금처럼 스터디 없이 실행합니다.

**구조 스터디가 푸는 바디.** 버전 16 모델에서 구조나 열-구조 스터디는 **푸는 바디**를 보입니다. 모델의 바디마다 재료와 함께 상자가 하나씩 있고 처음에는 모두 체크되어 있습니다([버전 16 18절](cad_document_v16.md)). 바디의 체크를 풀면 탄성 풀이에서 뺍니다. 메시와 열-구조 스터디의 열은 모델 전체의 것으로 남습니다. 그래서 열-구조 스터디 하나로 조립체 전체의 온도와 한 부품의 응력을 얻습니다. 그 부품만 체크해도 열은 모든 바디에서 풉니다. 모든 상자가 체크되어 있으면 스터디는 목록을 쓰지 않으며, 마지막으로 체크된 상자는 풀 수 없습니다. 상자 아래에 패널은 면이 모두 뺀 바디에 있는 구조 조건(이 스터디에는 쓰이지 않고 다른 스터디를 위해 남음)과, 양쪽에 면이 있어 실행이 거부되는 조건을 할 일과 함께 알립니다. 그런 스터디의 기록은 나열한 바디만 담을 때(그 값, 영역 이름, 사면체 몫)만 읽으므로, 스터디가 나열한 것보다 많은 바디의 결과를 그 바디들의 결과로 보이지 않습니다. 실행 결과는 푼 바디와 쓰이지 않은 구조 조건을 적고, 추정은 그 바디들의 사면체 몫을 알립니다. 빼낸 바디가 통째로 또는 일부 덮은 면 위의 지지나 하중은 그 면 전체에 작용하되, 나열한 다른 바디가 덮은 부분은 뺍니다. 실행의 형상이 현재 모델의 형상인 동안, 결과 아래에 그런 하중마다 한 줄이 그렇다고 알리고 포함한 부분을 덮은 빼낸 바디를 적습니다(*하중 bc72은(는) 면 …에서 함께 푼 바디 body6이(가) 덮은 부분…을 뺀 나머지에 작용하며, 빼낸 바디 body8이(가) 덮은 부분도 포함합니다*). 한 부품만 촘촘하게 메시하려면 **바디**에서 그 바디에 메시 크기를 주세요. 모델의 나머지는 그 부품에서 떨어진 곳에서 더 굵은 크기를 지키며, 모두 한 메시에 있습니다. 바디를 나열하면서 여러 메시로 나뉘는 스터디(열이나 전기 메시가 자신의 메시와 다름)는 메시를 만들기 전에 할 일과 함께 거부되며, 메시를 하나로 하거나(더 촘촘해야 할 곳은 바디의 메시 크기로) 모든 상자를 체크하면 실행됩니다. 연성 스터디도 바디를 나열할 수 있습니다. 열탄성 발열이면 열은 모든 바디에서 풀고 구조의 항은 나열한 바디에서만 받으며, 연성 줄 루프 아래의 구조는 절점에서 루프의 온도를 읽습니다. 상자 하나라도 체크가 풀려 있으면, 열-구조 스터디의 **열 메시** 옆에 패널이 열은 빼낸 바디까지 포함한 모델 전체에서 스터디의 메시로 푼다고 알리고, 열 메시가 메시와 다르면 실행 전에 경고합니다. 스터디 양식이 열려 있는 동안 모델 보기는 빼낸 바디를 모델과 메시 모두에서 흐리게 그리며, 상자의 체크를 푸는 즉시 **적용** 전에도 그렇게 합니다. 모든 상자가 체크되어 있거나 다른 종류의 스터디가 열려 있으면 보기는 전과 같습니다. 흐리게 그린 바디의 면을 고르면 선택 아래에 그렇다고 알립니다(*body6은(는) 스터디 study9 (Tension)에서 빠져 풀지 않습니다. 그 면은 이 스터디에 쓰이지 않으므로 …*). 그 면도 고를 수 있고 다른 스터디를 위한 조건을 줄 수 있습니다.

**중력과 가속도(계약 버전 16 19절, 제안).** 버전 16 모델의 구조나 열-구조 스터디는 **중력 / 가속도**를 보이며 처음에는 꺼져 있습니다. **중력 (−Z, 9.80665 m/s²)**은 한 번에 켭니다. 아니면 방향(−X부터 +Z)과 크기(m/s²)를 고르거나, **벡터 성분**으로 값 세 개를 넣습니다. 그러면 스터디가 푸는 모든 바디가 재료 밀도에 벡터를 곱한 체적력을 받습니다. 스터디는 바디 다음에 `acceleration_m_s2`를 쓰며, 영 벡터는 아무것도 쓰지 않습니다. 벡터는 장(場)이 자유로운 물체에 주는 가속도입니다. 부품 자체가 a로 가속되면(제동, 가진기, 정상으로 본 가동) −a를 넣고 중력이 작용하는 곳이면 중력을 더하므로, 위로 2 m/s²로 가속하는 승강기 위의 부품은 (0, 0, −11.80665)입니다. 실행 전에 이 묶음은 재료에 밀도가 없는 푸는 바디마다 그 재료의 밀도 칸으로 가는 버튼과 함께 이름을 알립니다(밀도가 없으면 실행이 거부되며, `CAD_MATERIAL_PROPERTY`가 그런 바디를 모두 적습니다). 뺀 바디가 있으면 그 무게는 가하지 않는다고, 열에 시간이 있는 열-구조 스터디에서는 무게가 t = 0부터 작용해 첫 저장 상태에 이미 처짐이 들어 있다고 알립니다. 결과는 바디마다의 무게와 합계(N)를 보입니다. 벡터를 mm/s²로 넣으면 천 배가 되므로 합계를 부품의 알려진 무게와 비교하세요. 스터디 양식이 열려 있는 동안 모델 보기와 메시 보기는 벡터를 모델 가운데에서 나가는 빨간 화살표로 그리므로, 부호나 축을 잘못 넣었으면 실행 전에 보입니다. 한계: 서버의 풀이가 아직 만들어지지 않아, 이 키가 있는 모델은 그때까지 다시 만들기에서 거부됩니다.

**메시에서 너무 뻣뻣한 1차 결과(계약 버전 16 20절).** 선형 사면체는 성긴 메시에서 덜 휩니다. 1차 구조 실행의 응력이 그것을 보이면(이웃한 사면체 사이에서 응력이 끊기면) 기록이 이를 적고(`stiff_cells`), 결과는 메시지에만이 아니라 바디 표 위, 최대 변위 옆에 알립니다. 주어진 하중(힘, 압력, 자체 무게)을 받는 부품이면 *이 메시에서는 1차 요소가 너무 뻣뻣해 이 결과는 덜 휩니다. body3은(는) 실제로 약 1.4배만큼 휩니다(요소 사이 응력의 끊김으로 낸 추정). 굽힘 응력도 대개 실제보다 낮게 나옵니다. 스터디를 2차 요소로, 또는 더 촘촘한 메시로 푸세요.*라고 적고, 그 바디의 최대 변위에 *(덜 휨)*이 붙습니다. 배수는 기록한 비의 역수이며, NIST CTC-01을 40 mm로 풀었을 때 비는 0.72였고, 2차 요소의 최대 변위는 1차의 1.43배였습니다(0.7919 mm와 0.5536 mm). 온도나 0이 아닌 처방 변위가 하중이면 요소가 너무 뻣뻣해 응력과 변위가 틀릴 수 있다고만 하고 처짐은 말하지 않습니다. 옆의 **2차로 풀기**는 모델의 스터디가 아직 1차일 때 한 번에(실행 취소 한 단계) 스터디를 2차로 바꿉니다. 결과는 다시 실행해야 보입니다. 경고가 없다고 결과가 정확한 것은 아닙니다. 5~15 % 뻣뻣한 부품은 알리지 않을 수 있고, 추정은 성긴 곡면도 메시가 놓친 응력 최댓값도 보지 못합니다.

**넓이 없이 닿은 도체([계약 버전 17 13절](cad_document_v17.md#13-넓이-없이-닿은-도체)).** 변이나 점으로만 닿은 두 도체에는 전류가 지날 넓이가 없습니다. 옆을 다른 바디가 채우면 요소가 그래도 전류를 흘려 보내며, 그 크기는 메시에 따라 다릅니다. 기록이 그렇다고 적으면(`contacts_without_area`) 실행 아래의 안내가 두 바디와 자리를, 전극에 그렇게 닿은 것이면 그 바디 하나를 적습니다. 그 실행의 전류와 열은 쓰지 말고, 둘이 면으로 닿게 하거나 사이를 떼십시오. 훑기는 값 몇 개에서 그런지 말합니다.

**전류에 비해 거친 메시([계약 버전 17 15절](cad_document_v17.md#15-메시가-담지-못하는-전류와-도체의-변에-닿은-전극)).** 전류가 메시의 요소로는 따라가지 못할 만큼 급히 꺾이거나 몰리는 곳에서는 저항이 틀리게 나옵니다. 끝난 `electric`이나 `joule` 실행이 약 2 % 넘게 어긋난 것으로 추정되면, 실행 아래의 안내가 추정한 오차, 바디와 자리, 거기에 쓸 메시 크기를 적습니다. 그 크기를 바디나 그 면에, 또는 모델 전체에 주고 다시 실행하십시오. 파일에서 연 실행도 판정하며, 저장한 기록은 그대로입니다. 훑기의 값들과 그런 실행 위의 구조 해석은 판정하지 않습니다. 그 점이나 joule 스터디를 따로 실행하십시오.

**거의 납작한 요소에 있는 최대 응력(계약 버전 16 22절).** 메시에는 거의 납작한 사면체가 몇 개 있을 수 있고, 그중 하나의 응력이 바디의 최대 응력이 될 수 있습니다(공개 시험 부품에서 23.7 MPa인데 멀쩡한 요소는 3.0 MPa까지). 기록이 그렇다고 적으면(`flat_maxima`) 바디 표 옆에 예를 들어 이런 알림이 나옵니다: *body3의 최댓값 11.93 MPa이(가) 거의 납작한 요소에 있어 믿기 어렵습니다(그런 요소의 응력은 주응력도 믿기 어렵습니다). 납작한 요소를 빼면 4.26 MPa입니다. 최대 응력을 확인하려면 그 자리의 면에 더 작은 메시 크기를 주고 다시 푸세요. 전체 크기만 줄이면 얇은 벽 곁의 요소는 그대로일 수 있습니다. 날카로운 안쪽 모서리에서는 줄일수록 계속 커지며 정해진 값이 없습니다. 모서리에 실제 반지름을 넣으세요.* 표는 최댓값을 그대로 두고 다른 값을 괄호로 더합니다. 납작한 요소를 뺀 값은 옳은 값이 아닙니다: 더 촘촘한 메시에서는 최대 응력이 그 값보다도 낮아졌고, 날카로운 안쪽 모서리에서는 계속 커질 수 있습니다. 전체 모델보다 그 자리의 면에 더 작은 크기를 주세요: 한 부품에서 전체 크기만 줄이자 얇은 벽 곁의 요소가 그대로여서 날카로운 모서리의 최대 응력이 자리 잡는 듯 보였지만, 면의 크기를 줄이자 계속 커졌습니다. 참된 최대 응력이 거의 납작한 요소에 있을 수도 있습니다. 여섯 경우에서는 보지 못했습니다. 비교와 스윕의 표는 새 요약 줄을 *납작한 요소를 뺀 최대 폰 미제스*라고 부릅니다.

**그 자리의 면에 메시 크기 주기.** 기록이 요소 근처의 면을 적으면(그 전의 실행에는 이름이 없고, 조립체의 면은 부품 정의에
속합니다) 알림 끝에 **이 자리의 면 N개에 X mm를 주고 사면체 세기**가 나옵니다. N은 요소가 직접 닿은 면입니다(기록이 어느 것인지
적지 않으면 적힌 면 모두). 시험한 부품에서는 적힌 면 모두와 같은 결과를 더 적은 요소로 냈습니다. X는 요소의 가장 짧은 모서리를 유효숫자 두
자리로 내림한 값입니다. 누르면 그 면들에 그 크기를 준 모델의 사면체를 **사면체 세기**처럼 셉니다(상태 표시줄에 **멈춤**이
있습니다). 셈이 실행의 한도(구조가 있는 실행은 750,000개)를 넘거나 멈추면, 요소의 가장 긴 모서리의 절반이 더 클 때 그 크기로
다시 셉니다. 한도 안으로 센 크기만 제안합니다: *이 면 N개에 X mm를 주면 사면체를 약 T개로 셉니다(한도 L개)*, 그리고 **이 면
N개에 X mm 설정**이 메시 크기 조건 하나를 실행 취소 한 단계로 더합니다. 더 작은 크기가 있는 면은 그대로 두고, 더 큰 크기는
바꾸며 몇 면인지 알립니다. 센 크기가 모두 한도를 넘으면 아무것도 설정하지 않고, 더 적은 면에 더 작은 크기를 조건에서 주면
맞을 수 있다고 알립니다. 면이 하나이면 실행의 메시 크기를 키우면 셈이 줄어든다고 알립니다. 이미 그 크기 이하가 있는 면에는 버튼 없이 그렇다고 알립니다. 메시 생성이나 실행은 저절로 하지
않습니다. **설정** 뒤에 메시를 만들고 다시 실행하세요: 새 최댓값은 더 클 수도 작을 수도 있고 옳은 값이라는 보장도 없으며,
알림이 그대로 남을 수도 있습니다.

**부품을 공기가 감싼 모델의 구조 스터디.** 감싼 바디를 빼는 둘러싼 영역에 영률이 없으면(라이브러리의 공기, 열 영역) 그 바디를 푸는 구조 스터디는 여유가 얼마이든 영률이 없어 거부됩니다. **푸는 바디**에서 둘러싼 영역의 체크를 풀면 부품만 풉니다. 그러면 공기와 맞닿은 부품의 면이 탄성 풀이에서 노출 면이 되어 지지와 하중을 둘 수 있고, 메시와 열-구조 스터디의 열은 모델 전체의 것으로 남습니다. 구조나 열-구조 스터디를 고르거나, 목록의 스터디가 아직 공기를 풀면 스터디 패널이 그렇다고 알립니다(*body6에는 영률이 없어 이 바디를 푸는 구조 스터디는 실행할 수 없습니다. 푸는 바디에서 body6의 체크를 풀면 …*).

**스터디 실행.** 스터디를 고른 상태에서 **스터디 실행**은 보이는 메시 설정으로 Studio 서버에서 작업을 시작합니다. 그 아래 줄이 실행을 따라갑니다. 메시 만드는 중, 전기장 푸는 중, 열 푸는 중(전체 단계 중 지난 단계), 추정할 수 있게 되면 남은 시간을 보여 줍니다. **실행 취소**는 바로 끝내고 아무것도 저장하지 않습니다. 끝난 실행은 정상 열해석처럼 스터디 이름과 함께 모델에 남고, 버튼 아래 줄과 메시지가 모두 그렇다고 알려 줍니다(*Warm-up 실행을 마쳤습니다: 이 모델의 결과 1. 결과에 나옵니다.*. 결과 번호는 정상 열해석과 스터디를 함께 모델마다 한 줄로 매기며, 결과와 비교에서도 같은 번호를 씁니다). 거부되거나 취소되거나 서버 시간 한도로 멈춘 실행은 같은 자리에서 그렇다고 알려 줍니다.

**재료와 전기 조건.** 버전 10 모델에서 재료 행마다 밀도(kg/m³), 비열(J/(kg·K)), 전기 전도율(S/m)을 더 받으며 모두 선택입니다. 칸을 비우면 그 속성을 지우고, 한 행의 **적용**은 실행 취소 한 단계입니다. 재료에 전기 전도율이 있는 바디는 전기·줄 발열 스터디에서 전기가 통하고, 나머지는 절연체입니다. *고른 면의 조건*에 *전위*(접지는 0 V)가 더해지는데, 한 면이 열 조건·메시 크기와 함께 가질 수 있는 전기 조건입니다. **고른 면을 전기 조건에서 빼기**도 더해집니다. 전기 조건이 없는 면은 전기적으로 절연됩니다.

**스터디 결과.** *결과*의 *스터디 실행*에 실행마다 항목이 있고 가장 최근 것이 열려 있으며, 현재 결과인지 그 뒤 모델의 어느 부분이 바뀌었는지 보여 줍니다. 전기·줄 발열 실행은 전극(입체로 들어가는 전류와 전위), 도체 바디(줄 발열과 전위 범위), 전력을 보여 주고, 전극이 둘인 스터디는 두 전극 사이 저항을 전위차를 전류로 나눠 보여 줍니다. 과도 실행에는 시간 단계 슬라이더가 있어 그 시각의 바디 온도 범위와 저장 열, 거기서 끝나는 단계의 조건별 열량, 그 시각에 장을 저장했는지를 보여 주고, 그래프는 바디별 최고 온도와 조건별 열량을 시간에 따라 보여 줍니다. **지도**는 실행이 보관한 장을 바디 표면에 보여 줍니다. 지도는 정상 열 온도장과 같은 머리줄과 색 막대(*결과 1 · Warm-up · 전위*, **모델 보기**) 아래 그래픽 보기에 그리고, 그 아래에 실행의 **보이는 바디**가 있습니다. 그래픽 보기에는 한 번에 결과 하나만 있으므로, 지도를 고르면 정상 열 온도장이나 다른 실행의 지도 자리를 가져가고 그 실행의 **지도**는 *지도 없음*으로 돌아갑니다. 구조 실행의 지도(von Mises가 먼저)도 같은 방식으로 그리며, 머리줄이 변형 배율을 부릅니다(*결과 1 · Tension · Von Mises 응력 · × 200*). 끝난 구조 실행은 끝난 정상 열 실행이 온도장을 보이듯 von Mises 지도를 바로 보입니다. **변형 배율**과 **자동**은 그 머리줄에 있고, 저장 시각은 실행 세부에서 정하며 지도가 따릅니다. 지도의 그림 영역은 그래픽 창에서 머리줄 아래 남은 자리에 맞추므로 스크롤하지 않아도 부품 전체가 보이고(머리줄이 자리를 너무 많이 차지하면 지도는 쓸 만한 높이를 지키고 창이 스크롤되어 그 아래 끝을 보임), 배율 때문에 변형된 모양이 부품보다 커지면 보기가 그만큼 넓어집니다. 범례 아래 한 줄이 색이 무엇인지 알립니다. 응력 지도는 표면 절점마다 둘레 사면체 응력의 부피 가중 평균(사면체마다 평균 응력 하나)이며 한 점의 최댓값이 아니고, 변위와 하중 온도는 절점 값입니다. 폰 미제스 지도의 가장 높은 색이 보이는 바디의 표에 있는 최대 폰 미제스보다 낮으면, 그 줄은 두 값과 이유를 덧붙입니다: 표는 사면체 평균의 최댓값이고, 절점마다 평균하면 그런 최댓값이 퍼집니다(NIST CTC-01에서 16.18 MPa와 40.12 MPa). 저장 시각마다의 온도(실행 전체에 한 색 범위) 또는 전위(도체 바디의 범위)이며, 범례가 함께 나옵니다.

**거부와 안내.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다.

- **재료.** 스터디에 필요한 밀도·비열·전기 전도율이 바디의 재료에 없으면 바디, 재료, 속성을 이름합니다.
- **전기 스터디.** 전기가 통하는 바디가 없는 모델, 전기가 통하지 않는 바디의 전기 조건(면을 이름함), 고정 전위가 없는 도체 바디(바디를 이름함, 접지는 0 V 전위)는 메시 전에 거부합니다. 면이 만나는 두 전기 조건은 값과 상관없이 거부합니다. 전극마다 자기 전류를 알기 위해서입니다.
- **크기와 수지.** 온도 이력이나 저장할 온도장이 너무 큰 과도 실행은 값의 개수와 한도를 알려 주고, 시간 단계를 줄이거나 저장 간격을 늘리라고 권합니다. 과도 열수지가 실패하면 그 시간 단계를 알려 줍니다.
- **실행.** 실행을 취소하면 아무것도 저장하지 않으며, 오류가 아니라 안내로 보여 줍니다. 서버 시간 한도로 멈춘 실행과, 다른 3D 계산이 도는 중에 요청한 실행도 그렇습니다.

### 고유 진동수(버전 17)

버전 17 문서는 **고유 진동수** 스터디를 받습니다([버전 17](cad_document_v17.md)). 지지를 둔 채 하중 없이, 부품이나
조립체의 가장 낮은 진동수와 각 진동수에서 진동하는 모양을 찾습니다. **스터디** 패널에서 *고유 진동수*로 **스터디
추가**를 누르면 가장 낮은 모드 **6**개를 찾는 스터디가 생깁니다. **모드 개수**는 1~40의 정수입니다. 이 스터디는 구조
스터디의 **요소 차수**, **푸는 바디**, **메시**를 가지며, 모서리 휘기와 가속도는 없습니다. 새 스터디는 새 구조
스터디의 규칙대로 맞으면 2차로 시작합니다([버전 16 29절](cad_document_v16.md)). 1차 요소는 굽힘에서 크게 뻣뻣해 굽힘
진동수가 높게 나오며, 패널이 그렇게 알립니다. 2차에서는 모서리가 곧게 남아 둥근 부품의 진동수에 다각형 면의 오차가
들어간다고 알립니다.

실행 전에 패널은 스터디가 빼거나 필요로 하는 것을 쉬운 말로 알립니다.

- 푸는 모든 바디에 영률, 푸아송 비, 밀도가 필요합니다(영률 표는 거부됩니다). 없는 바디의 이름을 대고 재료의 그 칸을
  여는 버튼을 붙이며, **재료**는 그 빈 칸에 스터디*에 필요*라고 표시합니다.
- 모든 바디는 직접 또는 접합된 바디를 거쳐 지지(고정, 대칭, 변위)를 가져야 합니다. 지지가 없는 바디는 실행이
  거부되므로 이름을 댑니다(자유 물체의 진동수는 이 버전에 없습니다).
- 압력과 힘 조건은 쓰이지 않습니다. 하중은 그것이 만드는 응력을 통해서만 진동수를 바꾸는데, 이 스터디는 그것을 다루지
  않습니다.
- 대칭면은 그 면에 대칭인 모드만 남기므로, 부품 전체의 가장 낮은 진동수가 빠질 수 있습니다.
- 분리된 접촉은 아무것도 전하지 않습니다. 두 쪽이 서로를 지나서까지 자유롭게 진동하며, 각 쪽에 지지가 따로 있어야
  합니다.

결과는 모드를 진동수 순으로 나열하고, x, y, z 축의 **유효 질량**(지지가 그 축으로 흔들릴 때 참여하는 질량)을 질량에
대한 몫으로(kg은 마우스를 올리면 보이고 CSV에 있음), 그리고 그 합을 보입니다. 진동수가 서로 0.1 % 안인 모드는 이름을 댑니다. 그 모양을 어떻게 섞어도
똑같이 맞으므로 그린 모양은 하나의 선택입니다. **모양 보기**는 고른 모드를 그래픽 보기의 부품 위에 변형하여 그리고,
가장 큰 변위에 대한 상대 변위(0~1)로 색을 칠하며, **정지**나 **움직임**으로 보입니다. 아래 문장은 움직임의 크기가
결과가 아니라고 말합니다. 모드에는 모양과 진동수가 있을 뿐 크기가 없으며, **그린 크기**가 그리는 크기를 정합니다(기본
모델의 10 %). 움직임은 다른 결과가 보기를 가져가거나 페이지가 가려지면 멈추고, 시스템이 움직임 줄이기를 요청하면
제공하지 않습니다. **모드 표 (CSV)**는 표를 저장하고, 실행의 내보내기 메뉴는 서버의 **메시 (Gmsh MSH)**와 **모드 (VTU, 모든 모드)**를
제공합니다. 한 파일에 모든 모드를 절점마다 벡터 `mode_<n>`으로, 진동수를 필드 데이터로 담습니다. XDMF는 Studio가 아니라
Python의 `simcase.export`가 씁니다. 고유 진동수 스터디의 훑기는
각 진동수를 목록의 순서로 보입니다(*모드 1의 진동수*가 모든 점에서 가장 낮음). 두 모드가 점 사이에서 교차하면 순서가
바뀌며, 페이지가 그렇게 알립니다.

### 좌굴(버전 17)

길이 방향으로 눌린 얇거나 긴 부품은 재료가 아직 견딜 수 있는 하중에서도 갑자기 옆으로 휘거나 주름질 수 있습니다. 이것이
**좌굴**입니다. 버전 17 문서는 **좌굴** 스터디를 받습니다([버전 17 17절](cad_document_v17.md)).
스터디는 가장 낮은 **하중 배수**, 곧 부품이 좌굴할 때 스터디의 하중에 곱해지는 수와 그때 부품이 휘는 모양을 찾습니다.
**스터디** 패널에서 **스터디 추가**로 *좌굴*을 고르면 가장 낮은 배수 **4**개를 찾는 스터디가 생깁니다(대칭인 부품은 배수가
같은 쌍으로 나오므로, 하나만 찾으면 쌍의 다른 하나를 놓칠 수 있습니다). **하중 배수 개수**는 1~40의 정수입니다. 스터디에는
구조 스터디의 **요소 차수**, **푸는 바디**, **중력 / 가속도**, **메시**가 있고, 모서리 휘기는 없습니다. 구조와 좌굴 사이에서
종류를 바꾸면 차수, 바디, 가속도가 남습니다.

좌굴은 2차로만 풀며, 새 스터디도 2차로 시작합니다. 1차에서는 실행이 거부된다는 것과 그 까닭을 패널이 알려 줍니다. 1차
요소는 좌굴 하중을 높게 내며, 가늘고 얇은 부품에서는 4 %에서 네 배 넘게까지 높습니다. 2차에서는 모서리가 곧으므로 둥근
부품의 배수가 조금 낮고(얇은 관에서 0.8 %), 같은 부품을 모서리를 휜 구조 스터디로 푼 것과 다르다고 알려 줍니다.

실행 전에 패널은 쉬운 말로 알려 줍니다.

- 좌굴이 무엇인지, 그리고 **배수는 스터디의 모든 하중에 무게까지 함께 곱해진다**는 것: 모든 하중이 그 배수만큼 커졌을 때
  부품이 좌굴합니다.
- 푸는 모든 바디에는 영률과 푸아송 비가 필요하고(영률 표는 거부), 가속도가 있으면 밀도도 필요합니다. 없는 바디는 이름을
  보이고, 재료의 그 칸을 여는 단추가 있습니다.
- 모든 바디는 구조 스터디처럼 직접 또는 접합된 바디를 거쳐 지지가 있어야 합니다.
- 0이 아닌 값으로 붙잡은 변위 지지는 배수가 그것까지 곱하므로 거부됩니다. 0으로 붙잡거나 힘이나 압력을 쓰세요.
- 바디에 압력, 힘, 가속도가 하나도 없는 스터디는 거부됩니다. 좌굴은 하중에 곱하는 배수이기 때문입니다.
- 대칭면은 그 면에 대칭인 모양만 남기므로, 부품 전체는 더 낮은 배수에서 좌굴할 수 있습니다.
- 분리된 쌍은 하중을 받을 때도, 좌굴할 때도 아무것도 전하지 않습니다.
- 접촉 쌍은 열-구조 스터디처럼 거부됩니다. 접촉이 있는 좌굴은 이 버전에 없고, 그 쌍을 분리로 다루면 눌러서만 붙들린 부품이
  그 붙듦을 잃기 때문입니다. 그 쌍을 접합이나 분리로 두거나, **푸는 바디**에서 한 바디를 빼세요.

거부는 좌굴이라는 말을 처음 듣는 사람도 알 수 있게 적습니다. 1차, 0이 아닌 값으로 붙잡은 변위, 하중이 없음(또는 서로
상쇄됨), 좌굴 하중이 없음(하중이 부품을 당기기만 하거나, 응력이 영률에 이르기 전에 좌굴시킬 만큼 누르지 못함. 누르도록 한
하중이라면 뒤집으세요), 요청보다 적은 배수를 찾음, 정확도 검사를 통과하지 못한 풀이, 필요한 메가바이트를 보인 메모리 부족입니다.

결과는 하중 배수를 낮은 것부터 나열합니다. 행마다 배수 아래에 그 뜻을 쉬운 말로 적고(*주어진 하중의 103배에서
좌굴합니다*. 1보다 작으면 *주어진 하중에 못 미치는, 그 0.103배의 하중에서 좌굴합니다*로 경고 표시), 그 옆에 덜 눈에 띄게 그
하중에서 부품의 가장 큰 응력을 보입니다. 표는 옆으로 스크롤하지 않아도 설정 패널에 들어갑니다. 이 응력은 붙잡힌 가장자리나 날카로운 모서리처럼 놓인 곳에서 메시 크기에 따라 크게 달라질 수 있으므로
(밑면을 붙잡은 기둥에서 5 mm에서 1.25 mm로 갈 때 배수는 0.06 % 움직였지만 응력은 +33 %), 표 아래에 그 위치를 적고 부품의
강도가 아니라 참고로 읽으라고 알려 줍니다. 재료에 항복 강도가 있으면, 첫 좌굴 하중에서 그보다 큰 응력을 받는 바디마다 경고가
더해집니다. 좌굴하기 전에 항복하므로(그 응력이 붙잡힌 가장자리에 있으면 항복할 수 있으므로) 배수는 부품의 강도가 아닙니다. 거의 같은
배수(대칭인 부품의 두 방향)는 따로 알려 주고, 지금 형상에서 푸는 바디의 면이 모두 평면이 아니면 모서리가 곧다는 것도
적습니다. **모양 보기**는 고유 진동수 스터디가 모드를 그리듯 좌굴 모양을 그래픽 보기의 부품 위에
**정지** 또는 **움직임**으로 그립니다. 모양에는 크기가 없으며, **그린 크기**가 얼마나 크게 그릴지 정합니다. **주어진 하중에서의
응력(초기 응력)**은 배수를 찾는 바탕인 구조 풀이를 구조 결과의 표와 지도 그대로 엽니다. **하중 배수 (CSV)**는 표를 저장하고,
내보내기 메뉴는 서버의 메시와 모든 모양과 초기 응력을 담은 VTU를 제공합니다. 좌굴 스터디의 훑기는 각 배수를 목록의 순서로
따라가며, 교차하는 두 배수는 순서가 바뀐다고 알려 줍니다. 복구 저장은 배수와 초기 응력 값을 지도 없이 보관합니다.

### 마찰 없는 접촉(버전 17)

**맞닿은 바디**에서 맞닿은 바디 쌍을 접합, 분리 옆의 **접촉**으로 둘 수 있습니다. 그러면 구조 스터디에서 두 바디는
맞닿은 곳에서 서로 누르고, 마찰 없이 미끄러지며, 하중이 떼어 놓는 곳에서는 떨어집니다. 처음에 닿지 않은 면은 접촉하지
않습니다. 쌍의 첫 바디가 그 압력을 읽는 쪽이며, 목록은 처음 쓴 순서를 지킵니다. **실행 취소**는 그 변경을
이름으로 보입니다(*body3·body8 접촉*). 바디가 더 이상 맞닿지 않은 쌍은 분리 쌍처럼 상태를 지닌 채 효과가 없습니다.

실행 전에 스터디 양식(정상 열은 그 실행 양식)이 실행이 푸는 접촉 쌍을 어떻게 다루는지 알려 줍니다. 정상 열 실행과
과도 열, 전기, 줄 스터디: 열과 전류는 접합 쌍처럼 지나가며, 접촉 자체의 저항은 셈하지 않으므로 하중이 바디를 떼어 놓을
곳까지 맞닿은 면 전체가 전합니다. 고유 진동수 스터디: 그 쌍은 분리이며 각 쪽에 지지가 따로 있어야 합니다. 열-구조
스터디: 이 버전에서는 접촉을 열, 응력과 함께 풀지 않으므로 실행이 거부됩니다. 그 스터디에서는 쌍을 접합이나 분리로
두거나 *푸는 바디*에서 한 바디를 빼세요. 구조 스터디: 어느 요소 차수에서든 접촉을 풀며 알림이 없습니다. 다만 두 바디를 접합 쌍이 한 그룹으로도 묶는 쌍(한 판에
각각 접합된 두 블록이 서로 맞닿은 경우)은 실행이 거부됩니다. 접촉은 그렇게 묶인 그룹 사이에서 풀고 한 그룹 안에서는 풀지
않기 때문이며, 폼이 실행 전에 그 그룹의 접합 쌍과 함께 알려 줍니다. 그 가운데 하나만 바꿔도 두 바디가 떨어지는 쌍을
이름 대므로 그 하나를 접촉이나 분리로 두거나(접합 쌍이 고리로 두 바디를 이으면 잇는 쌍이 남지 않을 만큼 여럿을), 그 쌍을
접합으로 두세요. 훑기는 그것이 고른 스터디의 알림을 보이며, 스터디가 한
바디를 뺀 쌍은 이름을 대지 않습니다.

접촉 쌍이 있는 구조 실행이 거부되면 할 일을 말로 알려 줍니다. 한 그룹 안의 쌍은 메시를 만들기 전에 그 그룹의 접합 쌍과
할 일을 알리며 거부됩니다. 폼이 실행 전에 알린 대로입니다. 지지 조건과 접촉을 합쳐도 움직일 수 있는 바디(판 위에 놓인
블록은 미끄러지고 돕니다)는 남은 움직임과 함께 이름을 대며, 그 움직임을 막는 지지 조건을 더하면 됩니다. 바디를 받치는
곳에서 떼어 놓는 하중은 밀기만 하는 접촉이 받아 줄 수 없으므로, 하중을 바꾸거나 그것을 받는 지지 조건을 더하세요.
하중이 떼어 놓는 방향은 단순할 때 이름을 댑니다. 부호가 붙은 한 축 방향(*위쪽, +z 방향*)이나 이름 댄 점을 지나는 한 축 방향 선을 축으로 한
회전이며, 섞인 움직임은 이름을 대지 않습니다.
하중은 평형이지만 접촉에서 멀어지는 한쪽으로 움직일 수 있는 바디는 자리가 정해지지 않으므로 그 움직임을 막는 지지
조건을 더하세요. 그 방향도 단순하면 위처럼 이름을 댑니다. 누르는 곳을 정하지 못한 풀이, 메모리 한도를 넘는 접촉
풀이, 검사를 통과하지 못한 접촉 결과도 해 볼 일(맞닿은 면의 메시 크기 줄이기, 키우기, 1차)과 함께 거부됩니다. 2차에서
메모리 한도 안에서 인수분해할 수 없는 접촉 풀이는 인수분해 없이 풀며, 실행의 자세한 내용에 *반복(AMG 전처리)으로
풀었습니다: …회.*라고 적힙니다. 그것도 맞지 않을 때만 거부되고, 서버에 PyAMG가 없으면 그것을 이름하는 문구로
거부됩니다(`pip install pyamg`). 스터디의 시간 한도 안에 끝나지 않을 접촉 풀이는 스스로 멈추고, 얼마나 갔는지(돈 초와
바디가 누르는 곳을 찾은 횟수)와 도움이 되는 일(메시 크기 키우기, 접촉하는 바디 줄이기, 1차)을 알립니다.

접촉 쌍이 있는 구조 실행의 결과는 맞닿은 쌍마다 *접촉한 바디* 아래에 누르는 힘, 쌍의 첫 바디가 받는 힘(벡터), 누르는
면적과 처음 맞닿은 면적, 최대 압력, 최대 틈(쌍이 얼마나 벌어졌는지, 반올림 수준이면 *0 (닫힌 채)*), 누르는 꼭짓점 수를 보여 줍니다. 최대 압력은 한
꼭짓점에서 읽은 값이라 접촉의 가장자리에서는 메시에 따라 달라지므로 믿을 값은 힘과 누르는 면적이며, 표 아래 알림이
그렇게 말합니다. 접촉 풀이의 경고는 말로 이어집니다(요소 크기에 비해 작은 누르는 면적, 이 메시에서 맞지 않는 최대
압력, 1차로 푼 휘어진 접촉, 직선 요소의 2차로 삼각형의 방향을 따라 푼 휘어진 맞닿은 면: 쌍과 면을 이름 대며, 힘은 몇 % 안에서
맞지만 최대 압력은 잰 경우에서 5~34 % 틀릴 수 있고 휘어진 모서리로 바로잡힘). 지도 목록의 **접촉 압력**은 압력을 0부터 최댓값까지 그립니다.
다른 바디와 맞닿은 면은 모델 안쪽에 있으므로, 맞닿은 면을 지닌 기록(`surface.contact_faces`)은 그 면을 따로 그립니다.
각 쌍의 첫 바디 쪽을 불투명하게, 모든 쌍에 한 색 범위로 칠하고, 모델의 나머지는 회색으로 비쳐 보이게 변형된 형상 위에
그립니다. 쌍이 둘 이상이면 지도 위의 **쌍** 선택이 모든 쌍이나 한 쌍만 맞춰 그리며, **보이는 바디**에서 첫 바디를 끈
쌍은 그리지 않습니다. 2차에서는 맞닿은 면을 10절점 면의 꼭짓점 삼각형으로 그리고,
1차에서처럼 꼭짓점의 압력으로 칠합니다. 그 면이 없는 기록은 바깥 표면에 압력을 그리며, 거기서는 맞닿은 면의 가장자리에만 보입니다.
요약에는 쌍마다 누르는 힘, 누르는 면적, 최대 압력, 최대 틈(`contacts/<쌍>/…`)이 더해지며, 훑기에서는 말로
이름이 붙습니다.
계약은 [CAD 문서 버전 17 계약](cad_document_v17.md#11-바디-사이의-마찰-없는-접촉)의 11절입니다.

### 가져오기, 정리, 영역(버전 16)

CAD 문서 버전 16([계약](cad_document_v16.md))은 가져올 때의 열린 셸 진단과 구조화된 읽기 경고, IGES 파일,
해석용 정리(`repair`, `defeature`), 영역(`enclosure`, `cavity`)을 가져오며, CAD 작업기와 Studio에 모두 들어 있습니다.
조립체 트리가 있는 STEP 파일은 기본으로 고른 솔리드를 부품 문서로 가져오며, 가져오기 대화상자에서 고르면 조립체
문서로 엽니다(4.2절, [조립체](#조립체버전-13)). 아직 구현되지 않은 것: 조립체를 둘러싼 영역(6.1절), 가져오기 미리보기(10절).

### 정리와 영역(버전 16)

버전 16 모델에서는 검사기의 **정리와 영역**이 [계약](cad_document_v16.md) 5·6절의 네 형상을 더하며, 반드시
미리보기를 거칩니다. **미리보기**는 형상을 더한 모델을 다시 만들고, 미리보기 막대의 **적용**이 이를 기록 하나로
남깁니다. 막대 옆에는 바디의 부피·넓이·면 수의 전후를 유효숫자 4자리로 보이며, 4자리로 둘이 같아 보이면 구별되는
자릿수와 상대 변화를 함께 보이고(*14638600 → 14638500 mm³ (−0.00075 %)*), 부피나 넓이가 1 %보다 크게 바뀌거나 작은 형상
지우기가 묶음을 하나라도 지우면 **적용** 전에 *이 변화를 확인했습니다* 상자를 켜야 합니다.

- **작은 형상 지우기**(`defeature`): 가장 큰 구멍 지름, 필렛 반지름, 모따기 너비. 편집하기 전까지는 메시 크기의
  0.05배로 제안하며, 적용한 크기를 mm로 저장합니다(비운 크기는 그 종류를 건너뜀). 미리보기는 찾은 묶음(구멍,
  필렛, 모따기와 그 크기·면)마다 **남기기** 상자를 보이고, 남기면 그 면들을 `keep`에 넣어 다시 미리봅니다. 면에
  참조가 없는 묶음은 남길 수 없습니다. 커널이 일부 묶음을 지우지 못하고 그 묶음마다 면 참조가 있으면, Studio가 그 면들을
  `keep`에 넣어 곧바로 다시 미리보고 미리보기 아래에 그 묶음을 적으므로(*CAD 커널이 지울 수 없는 묶음 n개를 이 미리보기는
  남깁니다*) **적용** 한 번으로 정리를 기록합니다. 면 참조가 없는 묶음이 있거나(남길 수 없음, 크기를 줄이세요) 검색이 시간
  한도에서 멈췄으면 미리보기가 그 목록과 함께 거부되고, *지울 수 없는 묶음 n개를 남기고 다시 미리보기* 단추가 남길 수 있는
  묶음의 면을 `keep`에 넣습니다. 검색이 시간 한도에서 멈춘 거부는 그렇다고 알리며, 보관하지 않고 다음
  미리보기에서 다시 재생합니다.
- **구멍, 필렛, 모따기 찾기**(정리할 형상 미리 보기, 5.2절 "바디가 가진 크기"): 크기를 적용하기 전에, 이 단추는
  고른 바디로 `defeature_survey`를 정해 모델을 다시 만들도록 서버에 요청합니다. 이 다시 만들기는 아무것도 지우지 않고
  바디의 구멍, 필렛, 모따기를 알려 줍니다. 예: "body3: 구멍 4개 ⌀ 2–6 mm · 필렛 2개 R 1–2 mm · 모따기 1개 1.414 mm
  너비." 묶음마다 크기와 면 수를 보입니다. 크기를 입력하는 대로 그 크기가 지울 묶음은 *지움*으로 표시되고 보기에서
  강조됩니다("이 크기로는 묶음 7개 중 3개를 지웁니다"). 나머지는 크기보다 크다고 표시합니다. 크기가 지우는 묶음이 없으면
  *이 크기로는 아무것도 지우지 않습니다*라고 하고, 남기지 않은 가장 작은 묶음을 내놓습니다. 예: **가장 작은 필렛 반지름
  0.107 mm 쓰기**. 그 묶음을 지우도록 크기를 유효숫자 세 자리로 올린 값이며, 누르면 그 종류의 칸에 넣습니다. 칸이 저절로
  채워지지는 않습니다. 묶음의 **남기기**는 그
  면 참조를 작은 형상 지우기의 `keep`에 넣어 그 묶음을 남깁니다. 이어서 **미리보기**가 실제로 지운 결과를 보이고,
  **적용**이 이를 이력 한 단계로 더합니다. 바디의 면, 부피, 넓이가 그대로인 미리보기(커널이 묶음을 지우지 못했거나 이
  크기의 묶음이 없음)는 *이 크기로는 아무것도 지우지 않습니다. 바디가 그대로이므로 적용할 것이 없습니다*라고 하고,
  막대는 **적용**과 **취소** 대신 **닫기**를 보입니다. 미리보기에서 CAD 커널이 지울 수 없다고 한 묶음은 찾기에서
  *지울 수 없음(미리보기에서 CAD 커널이 거부함)*으로 읽히며, 지울 묶음의 수에 더는 들지 않습니다. 찾기는 지금 모습의 모델에 대한 것이라, 모델이나 바디가 바뀌면 버립니다. 조건이 쓰는 면을 없애는 정리나 편집은 조건마다 없어질 면의 수와 함께 거부됩니다(*이 변경은 조건이 쓰는 면 13개를 없앱니다: 대류(bc7) 11개, 대류(bc8) 2개.*, 버전 16 9절). 그 아래 **이 면들 고르기**는 지금 모습의 모델에서 그 면들을 고르고, **조건에서 빼고 적용**은 그 면들을 조건에서 뺀 채 변경을 적용하며 실행 취소 한 단계입니다. 남는 면이 없어질 조건은 이름을 들어 알리고, 편집이나 조건이 바뀔 때까지 두 번째 단추를 쓸 수 없습니다. 면 전체에 걸리는 합력인 힘은 그 합력 전부가 남은 면에 걸린다고 알립니다.
  찾기는 가장 큰 크기에서 찾은 묶음을 알리며, 더 작은 크기의 작은 형상 지우기는 면을 다르게 묶을 수 있으므로 답은
  미리보기입니다. 찾은 것이 없는 바디는 "body3에서 구멍, 필렛, 모따기를 찾지 못했습니다. 지울 것이 없습니다."라고
  알립니다. 시간 한도에서 멈춘 검색은(이 버전에서는 일어나지 않음) 그때까지 찾은 것만 보이며 답을 보관하지 않는다고
  알립니다. 모델 이력의 이 지점에 없는 바디와, 커널이 찾기를 위해 읽지 못하는 바디는 문장으로 거부합니다. 조립체에서는
  편집기 대신, 정리는 부품 모델의 바디에서 한다고 알립니다: 부품을 따로 모델로 열어 정리한 뒤 놓으세요.
- **수리**(`repair`): 꿰매기 틈(1 mm 이하), **빠진 면 덮기**, 그리고 *짧은 모서리와 얇은 면* 아래의 두 크기
  (이 버전에서는 바디 허용오차 이하). 미리보기와, 적용 뒤 형상 트리의 수리 행은 수리가 한 일(덮은 구멍과 그중 평면으로 덮은
  수, 꿰맨 쌍) 또는 고칠 것이 없었음을 보입니다. 틈 옆의 면을 제 곡면 위로 늘려 만나게 해 정확히 닫은 수리(`method`
  `extend`)는 그렇게 닫았고 공차가 커지지 않았다고 알립니다. 꿰맨 틈이 허용된 공차 덕분에만 검사를 통과했으면(질문 Q14) 공차가
  얼마나 커졌는지 알립니다: "꿰맨 자리의 공차가 0.2 mm로 커졌습니다." **CAD 파일
  가져오기…**에서 목록이 1 mm 이하의 꿰매기 틈을 추정한 열린 솔리드는 *틈 약 X mm로 꿰매는 수리와 함께
  가져오기*를, 자유 모서리가 평면 고리를 이루는(평평한 면이 빠진) 열린 솔리드는 *빠진 면을 새 평면으로 덮는 수리와
  함께 가져오기*를 제안합니다. 켜면 솔리드와 그 수리를 기록 하나로 가져오고(계약은 뒤따르는 수리에 열린 솔리드를
  넘깁니다), 셸이 닫히는지는 다시 만들기가 정합니다. 가져오기가 허용 오차 시험만으로 거부하는 닫힌 솔리드, 곧 목록이
  수리에 넘기는 솔리드(`hand_over`)에는 *커널 검사가 허용 오차보다 넓다고 보는 약 X mm까지의 틈을 닫는 수리와 함께
  가져오기(…)*를 제안하고 통과하지 못한 시험을 종류와 번호로 적습니다(*SmBrep::Test #0, #1, #2*. 커널의 메시지는 그 줄의 확인 알림에 있음). X는 목록의 `hand_over_gap_mm`을 올림한 값입니다. 그보다 작은 틈이면
  가져오기가 거부되기 때문입니다. 이런 솔리드는 수리 없이 고를 수 없습니다. 통과하지 못한 시험이 모두 원뿔 꼭짓점 시험(`SmSurface #5`, `SmSurfOfRevolution #10`, NIST STC-07)이면, 제안은 대신
  검사가 아주 살짝 벌어져 있다고 보는 원뿔 끝을 정확히 닫는 수리(점이 최대 약 X mm 움직임)이며 면, 모서리, 공차는 그대로라고 말합니다. 가져온 뒤
  수리 줄은 고친 곳의 수와 가장 큰 이동과 함께 *원뿔 끝을 닫았습니다*라고 씁니다(버전 16 5.1절, 방법 `apex`). 수리와 읽은 그대로 받아들이기를 둘 다 제안받는
  솔리드(NIST FTC-11)는 모양을 바로잡는 수리를 먼저 보이고, 하나를 켜면 다른 하나는 꺼집니다. 곡면 모델에는 수리를 제안하지 않습니다. 무엇이 뒤따르든 그
  가져오기는 거부되기 때문입니다. 꿰맨 틈은 남기는 공차가 계약이 허용하는 한도 안이면
  커널 검사를 통과하고(질문 Q14), 그보다 넓으면 유효하지 않음으로 거부됩니다.
- **둘러싼 영역**(`enclosure`): 모든 바디나 고른 바디를 둘러싸는 상자·원기둥·구. 여백은 하나로 주거나, 상자는
  면마다, 원기둥은 축을 중심으로 반지름 방향 하나와 축 방향 둘로 줍니다. *둘러싼 바디는 빼기*가 기본으로
  켜져 있습니다. 여백은 비어 있는 채로 시작하며, 칸과 한 줄에 고른 바디의 가장 긴 변의 4분의 1(유효숫자 두 자리, NIST
  STC-07에서 78 mm)을 안내로 보입니다. 값을 대신 넣지는 않습니다. 면 목록 아래의 *enclosure5(body6)의 바깥 면 6개 고르기*는 둘러싼 영역의 바깥 면을 한 번에
  고릅니다(Shift나 Ctrl을 누르면 선택에 더함). 공기 영역 바깥에 조건을 줄 때 씁니다. 다시 만들 때마다 블록에서 부품을
  잘라 내므로 부품만 있을 때보다 몇 배 오래 걸릴 수 있습니다: 면이 약 300개인 공개 부품에서 둘러싼 영역 전에는 20~30초,
  뒤에는 55~66초가 걸렸습니다. 그래서 다시 만들기나 메시 생성이 CAD 작업기의 시간을 넘으면, 거부는 파일이 아니라 둘러싼
  영역을 시간이 드는 까닭으로 들고, 그것을 지우면 블록 없이 진행한다고 말합니다.
- **빈 공간**(`cavity`): 속이 빈 바디와 빈 공간 번호(1부터, 저장은 0부터)와, 모델 답이 알려 주는 그 바디의 빈 공간 수("N개 중").

형상 트리에서는 네 형상마다 자기 입력 칸(크기, 틈과 고칠 크기, 명령에 적힌 꼴 그대로의 여백, 원기둥의 축,
*둘러싼 바디는 빼기*, 속이 빈 바디와 빈 공간 번호, 그리고 **빼기**가 붙은 남긴 면이나 둘러싼 바디)을 보이며, 이를
바꾸는 것도 **미리보기**와 미리보기 막대의 **적용**으로만 합니다.
작은 형상 지우기 행은 남기는 면의 수를("keeps 2 faces"), 빈 공간 행은 양식처럼 1부터 센 빈 공간 번호를("void 1 of
body3") 보입니다.

Studio는 각 형상의 답을 계약대로 그 바디의 항목(`repairs`, `defeatures`, `voids`)에서 읽습니다. 브라우저 검사는
네 명령을 만드는 CAD 작업기로 이 화면을 확인합니다. 판의 구멍·필렛·모따기가 **남기기**가 붙은 묶음으로 나열되고
**적용** 전에 확인을 받으며, 커널이 지우지 못하는 구멍은 같은 미리보기에서 남기고 그 아래에 이름을 적은 뒤 나머지가
지워집니다. 10 mm 정육면체를 5 mm 여백으로 둘러싼 상자 영역(7000 mm³), 속이 빈 상자의 빈 공간 하나(1000 mm³, "1개
중"), 윗면이 안쪽으로 들어가거나 들린 상자를 정확히 닫았다는 문구가 트리와 미리보기에(가져오기 대화상자의 제안으로
가져와도) 보이는 것, 안쪽으로 들어가면서 들리기도 한 뚜껑을 공차를 허용해 꿰맨 수리의 공차 줄이 트리에 보이는 것도
확인합니다. 명령을 읽기만 하고
만들지 않는 작업기는 각 명령을 이름으로 거부하고 **적용**은 꺼진 채입니다.

### 가져온 솔리드의 이름과 색(버전 16)

CAD 문서 버전 16(8단계)에서는 `import`가 표시용 `name`(1~80자, 공백만은 안 됨)과 `appearance`
`{"color": [r, g, b]}`(각 성분 0~1)를 가질 수 있습니다. Studio와 CAD 작업기는 두 키를 똑같이 읽고 검사하고
저장합니다. 두 키가 없는 버전 15 가져오기는 전과 같이 읽고 재생하며, 버전 15 파일에서는 어느 키든 알 수 없는
키입니다. 형식이나 모양이 틀리면 그 키(또는 색 성분)에서 `CAD_SCHEMA`로, 0~1을 벗어난 성분은 그 성분에서
`CAD_RANGE`로 거부합니다. 두 키는 표시용일 뿐이어서 면, 조건, 메시 키를 바꾸지 않으며, 이것만 바뀌면 저장한
실행은 현재 결과로 남습니다. **CAD 파일 가져오기…**는 목록에서 이 값을 채웁니다. 이름은 솔리드의 라벨, 없으면
부품 이름을 80자로 자른 것이고, 색은 파일이 그 솔리드에 준 색입니다. 형상 트리는 이름과 색 견본을 보입니다.
이름이나 색만 바꾼 가져오기는 형상 편집이 아니어서 조건을 옮기지 않고, 보이던 메시도 그대로 둡니다. **교체…**는 가져오기의 이름과 색을
지킵니다. 새 파일이 다른 값을 주면 파일 패널이 두 값을 함께 적고 모델이 자기 값을 지켰다고 알리며, 값이 없는
가져오기(버전 16 이전에 만든 것)는 새 파일의 값을 받고 패널이 그렇게 알립니다. Studio는 아직 이 값을 손으로
편집하지 않습니다.

### 회전 직선을 원래의 곡면으로 읽기(버전 16)

IGES 파일과 일부 STEP 파일은 원기둥, 원뿔, 평평한 끝면을 축 둘레로 돌린 직선으로 적습니다. `"surfaces": "analytic"`이
있는 가져오기는 그런 면이 정확히 원기둥, 원뿔, 평면 중 하나일 때 그 곡면으로 읽고, 다른 면은 적힌 그대로 둡니다
([CAD 지원](cad_support.md)). **CAD 파일 가져오기…**는 새 가져오기마다 이 키를 씁니다. **교체…**는 각 가져오기의
읽기를 적힌 대로 둡니다. 키가 있던 가져오기는 그대로 지니고, 없던 가져오기는 없는 채로 둡니다. 교체로 읽기가 달라지면
모델 면의 종류와 참조가 달라질 수 있기 때문입니다. 파일에서 연 모델은 가져오기를 그대로 둡니다. 키를 저절로 더하지
않으므로 이미 있는 모델은 전과 똑같이 재생됩니다. 키는 가져오기의 버전 7 키 뒤, 이름 앞에 둡니다. 다른 값은 그 키에서
`CAD_SCHEMA`로 거부하고 영어와 한국어로 알립니다. 키를 들여온 문서 버전은 상수 하나(`CAD_SURFACES_VERSION`, 16)입니다.
가져온 뒤 알림은 바뀐 면이 있을 때 한 문장을 더합니다. "회전 직선으로 적힌 면 3개를 원래의 원기둥·원뿔·평면으로
읽었습니다(body3)." 셋 중 정확히 하나가 아닌 면이 있으면 몇 개가 적힌 그대로인지도 알립니다. 바뀐 면이 없으면,
작업기가 적힌 그대로 다시 읽은 솔리드를 포함해 아무것도 더하지 않습니다.

### 정리 명령과 영역 명령(버전 16)

Studio와 CAD 작업기는 버전 16의 5절과 6절에 있는 네 명령을 같은 코드, 포인터, `params`로 똑같이 읽고
검사하고 저장합니다. 이 명령을 담은 버전 15 파일은 알 수 없는 명령으로(`op`에서 `CAD_SCHEMA`) 거부하며,
`merge_faces`는 어느 버전에서든 그렇게 거부합니다.

- `repair` `{"op", "id", "body", "gap_mm", "short_edge_mm"?, "sliver_mm"?, "patch_holes"?}`와 `defeature`
  `{"op", "id", "body", "holes_mm"?, "fillets_mm"?, "chamfers_mm"?, "keep"?}`는 앞선 바디를 그 자리에서
  고칩니다(그 바디를 만드는 형상이 없으면 `body`에서 `CAD_ID_UNKNOWN`). `gap_mm`은 0보다 크고 1 mm 이하,
  `short_edge_mm`와 `sliver_mm`는 0 이상, 각 defeature 크기는 0보다 커야 합니다(그 키에서 `CAD_RANGE`). 이
  크기는 문서 단위와 상관없이 밀리미터입니다. defeature는 크기를 하나 이상 주어야 하고(명령에서
  `CAD_SCHEMA`) `keep`에는 면 참조를 128개까지 둡니다(`keep`에서 `CAD_SCHEMA`).
- `enclosure` `{"op", "id", "body", "shape", "around", "margin", "axis"?, "subtract"?}`와 `cavity`
  `{"op", "id", "body", "from", "void"?}`는 새 바디를 만듭니다. `around`는 `"all"`이거나 앞선 바디를 64개까지
  한 번씩 적은 목록입니다(`CAD_SCHEMA`, 없는 바디는 `around/<k>`에서 `CAD_ID_UNKNOWN`). 둘러쌀 바디가 없는
  외곽 영역은 `CAD_ENCLOSURE` `empty`입니다. 상자는 여유 하나 또는 `[low, high]`로 된 `{"x", "y", "z"}`, 원기둥은
  `axis`(`x`, `y`, `z`, 기본값 `z`. `axis`를 준 상자나 구는 `axis`에서 `CAD_SCHEMA`이며, 상자나 구로 바꾸면 축을
  뺌)에 대한 `{"radial", "axial"}`, 구는 여유 하나를 받습니다. 여유는 문서 단위이며
  0부터 10^6 mm까지이고(`value`, `value_mm`, `limit_mm`와 함께 `CAD_RANGE`), 단위를 바꾸면 함께 바뀝니다.
  `from`은 앞선 바디를 가리키고 `void`는 0부터의 정수입니다.

바디를 고치거나 가리키는 형상은 그 바디에 딸린 형상입니다. 그 바디를 만드는 형상을 지우면 `CAD_FEATURE_IN_USE`로
거부하고, `keep`이 패치를 가리키는 repair를 지울 때도 그렇습니다. 형상을 그것이 가리키는 것보다 앞으로 옮기면
`CAD_FEATURE_ORDER`입니다. 형상 트리는 네 명령을 보이고, 조건 편집기는 그 면(repair의 패치, enclosure의 옆면,
cavity의 벽)을 말로 적습니다. 작업기는 네 형상을 모두 만듭니다. 각 형상이 다루지 못하는 것은
[지원 문서](cad_support.md)에 있고, 거부 `CAD_REPAIR`, `CAD_DEFEATURE`, `CAD_ENCLOSURE`, `CAD_CAVITY`는 명령과 이유를
함께 말합니다.

### 구조 스터디의 요소 차수(버전 16)

버전 16 문서의 `structural` 또는 `thermo_structural` 스터디에는 정수 1 또는 2인 `element_order`를 다른 키 뒤,
`mesh`, `heat_mesh`, `coupling` 앞에 둘 수 있습니다([계약 15절](cad_document_v16.md#15-구조-연구의-2차-요소)).
없으면 지금처럼 1차입니다. 쓰는 쪽은 1을 적지 않고, 읽는 쪽은 적힌 1을 받아들입니다. Studio와 CAD 작업기는 이 키를
똑같이 읽고 검사합니다. 다른 종류의 스터디, 버전 15 파일, 정수가 아닌 값, 순서가 틀린 자리에서는
`/studies/<i>/element_order`에서 `CAD_SCHEMA`로, 1과 2가 아닌 정수는 그 자리에서 `CAD_RANGE`로 거부합니다.
Studio의 `addStudy`와 `editStudy`는 이 키를 다른 스터디 필드처럼 받고, 1로 정하면 키를 지웁니다. 2에서 실행은
10절점 사면체로 풉니다. 2차 실행을 담은 세션이나 프로젝트도 다른 것처럼 저장하고 엽니다. Studio의 판독기는 기록의 `solver`, 메시의 `element_order`와 `quadratic_nodes`, 장의 `quadratic_edges`, 10절점 메시 모든 절점의 변위(와 하중 온도)를 받으며, 배열이 메시와 맞지 않는 기록은 여전히 거부합니다. 표면이 접합된 접촉의 테두리 절점을 바디마다 정점 하나로 나눈 구조 기록은 `analysis_adapter` 3입니다(버전 11 10절). Studio는 2와 3을 읽고, 저장과 열기에서 3을 지키며, 지도를 뺀 기록은 2로 씁니다. 2차 실행의 세부는 기록의 `solver`로 탄성 연립방정식을 어떻게 풀었는지도 알립니다: *직접 분해로 풀었습니다.*, *반복(AMG 전처리)으로 풀었습니다: 436회.*, 반복이 받아들여지지 않았으면 *반복 …회(…)가 받아들여지지 않아 직접 분해로 풀었습니다.* 반복의 둘째 풀이를 하지 않았으면(`solver.refinement` `"skipped"`) 줄에 *첫 풀이를 바로잡고 확인하는 둘째 풀이는 하지 않았습니다. 첫 풀이가 남긴 불균형이 하중의 1e-13 이하였습니다. 결과에는 확인이 하나 적습니다.*가 붙습니다. `solver`가 없는 기록에는 이 줄이 없습니다. 첫 풀이가 메모리 한도에서 멈춰 분해를 금하고 구조를 다시 풀었으면(`solver.memory_stop`, 버전 16 15.5절) 그 앞의 한 줄이 이를 알립니다: *직접 분해 풀이가 메모리 한도 2,048 MB에서 멈춰(최대 상주 2,102 MB), 구조를 AMG 반복으로 다시 풀었습니다.* 멈춘 방법이 최대치를 재지 못했으면 괄호를 빼고, 두 번째 풀이가 아무것도 반복하지 않았으면 *분해 없이 다시 풀었습니다*라고 씁니다. Studio는 이 키를 `factorized`가 false이고 15.5절이 든 방법일 때만 읽고, 저장과 열기에서 지킵니다. 10절점 VTU와 XDMF 내보내기, 실행 전 추정의 2차 수도 구현되었습니다(버전 16 15.5절과 15.6절).

스터디 패널에서 버전 16 모델의 구조 또는 열-구조 스터디에는 **요소 차수**가 있습니다: *1차 (4절점 사면체)* 또는
*2차 (10절점 사면체)*. **적용**은 2를 쓰거나, 1이면 키를 지웁니다. 1차에서는 패널이 한 줄로, 1차 요소는 굽힘 처짐을 크게 작게 낼 수 있고 부품이 굽는 경우 2차를 권한다고 알립니다. 새 구조 스터디는 맞으면 2차로 시작합니다(아래 *새 구조 스터디가 시작하는 차수* 참조). 키가 없는 스터디는 전처럼 1차입니다.

얼마나 작은지는 NIST의 공개 STEP 부품 다섯에서 재었습니다. 재료는 알루미늄(E 69 GPa, ν 0.33), 평면 하나를 완전히 고정하고
가장 멀리 떨어진 다른 평면에 두 면을 잇는 선과 직각으로 100 N을 가했습니다. 메시 크기는 경계 상자 대각선의 1/20이고,
두 차수에 같은 곧은 변의 사면체 메시를 썼습니다. 값은 하중 면의 하중 방향 평균 처짐입니다. 같은 메시에서 1차 요소는 2차
요소보다 처짐을 6–73 % 작게 냈고, 가장 큰 차이는 두께 3 mm인 판에서 나왔습니다. 이 값은 이 부품들에서 이 조건으로 잰
값이지 다른 부품에 맞는 범위가 아닙니다. 부품, 고정, 하중, 메시 크기가 다르면 차이도 달라집니다.

| 부품 | 상자(mm) | h(mm) | 사면체 | 하중 | 1차(mm) | 2차(mm) | 1차가 작은 정도 |
|---|---|---|---|---|---|---|---|
| 827-9999-907 | 5.56 × 5.56 × 25.27 | 1.32 | 2,649 | x | 0.239384 | 0.260018 | 7.9 % |
| nist_ftc_11_asme1_rb | 63 × 63 × 3 | 4.46 | 10,387 | x(원판의 면 안) | 4.08069e-6 | 4.35857e-6 | 6.4 % |
| nist_ftc_09_asme1_rd | 190.5 × 3.04 × 279.4 | 16.91 | 36,459 | y(판 두께 방향) | 1.95171 | 7.31399 | 73.3 % |
| nist_ftc_10_asme1_rb | 158 × 31 × 75 | 8.88 | 127,487 | y | 0.125087 | 0.164010 | 23.7 % |
| nist_ctc_01_asme1_rd | 800 × 450 × 150 | 46.50 | 144,549 | z | 0.0900153 | 0.114204 | 21.2 % |

이 비율은 두 차수 사이의 차이이지 정확한 해에 대한 오차가 아닙니다. 예를 들어 827-9999-907의 2차 값은 원이 다각형으로
메시되어 그 자체가 기준보다 2.8 % 큽니다. 1차 값은 Studio의 값입니다. 마지막 세 메시의 2차 값은 같은
절점에서 CalculiX 2.21(C3D10)로, 스레드 하나로 푼 것입니다. ftc_10은 같은 메시를 galerkin의 반복으로 푼 값과 3e-8까지 같습니다. ftc_09는 이제 Studio도 2차로 풀며(직접 분해) 이 값과 1e-7까지 같습니다. ftc_10과
ctc_01(미지수 약 63만, 73만 개)의 굽힘은 실행 시간 한도 900 s에서 멈춥니다. ftc_11은 얇은 원판을 면 안으로 민 경우여서 굽힘 부품의 예가 아닙니다.

**곡선 2차 요소**(`"element_order": 2` 옆의 `"element_shape": "curved"`,
[계약 17절](cad_document_v16.md#17-곡선-2차-요소))는 둥근 면의 모든 변에서 중간 절점을 CAD의 면 위에 놓습니다. 그래서 원이
다각형이 되지 않습니다. 기본은 곧은 변입니다. 원의 조각 수를 같게 하고 독립된 기준과 견준 값은 다음과 같습니다. 827-9999-907은 지름 5.6 mm,
길이 25 mm의 단이 있는 관이며 NIST가 공개한 [NIST-D2MI-Models.zip](https://www.nist.gov/system/files/documents/el/msid/infotest/NIST-D2MI-Models.zip)에 들어 있습니다. 메시 크기는 대각선의 1/20입니다.

| 모델 | 값 | 곧은 변, 12조각 | 휘어진 변, 12조각 | 곧은 변, 24조각 |
|---|---|---|---|---|
| 827-9999-907, 속이 빈 회전체 부품 | 온도 상승 | −1.4 % | −0.1 % | −0.4 % |
| 같은 부품 | 굽힘 처짐 | +3.1 % | −0.4 % | +0.7 % |
| 같은 부품 | 미지수 | 23,784 | 24,855 | 75,171 |
| 칩 패키지의 1/4, 2 mm | 접합 온도 상승 | −0.4 % | −0.6 % | −0.2 % |
| 같은 패키지 | 휨 | +3.5 % | +3.3 % | +3.7 % |
| 구멍이 있는 판 | 절점에서 읽은 최대 응력 | +7.2 % | +0.2 % | +4.2 % |
| 필렛이 있는 브래킷 | 절점에서 읽은 최대 응력 | −6.8 % | −2.0 % | −0.4 % |

- **쓰면 좋은 때**: 둥근 면이 하중이나 열이나 지지를 받을 때, 부품 자체가 둥글고 굽을 때, 구멍이나 필렛의 응력을 볼 때입니다.
  원이 12조각이 되도록 곡면 허용 오차를 정하십시오. 기본값에서는 흔히 8조각이며, 이때 구멍의 응력은 변이 휘어도 8 % 작습니다.
- **필렛의 최대 응력에는 90도에 여섯 조각이 필요합니다.** 높이가 80에서 40 mm로 바뀌는 납작한 계단형 막대 하나에서 쟀습니다(평면 변형, 인장,
  크기 5 mm). 기준은 다른 두 프로그램이 0.04 % 안에서 일치하는 2차원 값입니다. 필렛의 최대 폰 미제스 응력이며 괄호 안은 조각 수입니다.
  굽힘의 값도 이것과 몇 포인트 안이었습니다.

  | 필렛 반지름 | 곡선 허용오차 | 휘어진 2차, 절점 | 1차, 요소 평균(1차 실행의 표에 나오는 값) |
  |---|---|---|---|
  | 1 mm | 0.1 mm (기본) | −5.6 % (2) | −20.2 % (2) |
  | 1 mm | 0.05 mm | −2.8 % (3) | −18.1 % (3) |
  | 5 mm | 0.1 mm (기본) | −0.8 % (4) | −11.3 % (4) |
  | 5 mm | 0.05 mm | +0.8 % (6) | −5.2 % (6) |
  | 10 mm | 0.1 mm (기본) | −0.9 % (6) | −10.8 % (6) |

  크기 10, 5, 2.5 mm와 두 하중에서 절점 값은 여섯 조각 이상이면 2 % 안이었고, 네 조각이면 최대 6 %, 세 조각이면 9 %, 두 조각이면
  31 % 낮았습니다. 곡선 허용오차를 반지름의 0.012배 이하로 주면 여섯 조각이 됩니다. 작은 필렛이 많은 부품에서는 가장 작은
  반지름의 0.012배를 모델 전체에 주면 거부될 수 있습니다(요소가 너무 많거나, 그렇게 잘게 나눌 수 없는 면이 있음). 그때는 관심 영역만 남긴
  모델에 쓰거나, 더 적은 조각을 받아들이십시오. 축의 어깨처럼 곧지 않은 필렛은 재지 않았습니다.
- **이득이 없는 때**: 칩 패키지처럼 작은 둥근 접합이 있는 평평한 적층입니다. 여기서는 메시 크기의 오차가 더 큽니다. 크기를 2에서
  0.2 mm로 줄이면 휨의 오차가 +3.5에서 +0.9 %로 줄었지만, 2 mm에서 변을 휘면 +3.5에서 +3.3 %로 바뀌었을 뿐입니다. 범프가 10·12·14개인
  칩 패키지에서도 이제 모든 둥근 면이 휘지만, 이 사정은 같습니다.
- **절점의 최대 응력.** 휘어진 변으로 푼 기록에는 사면체 평균 옆에 바디마다 이 값과 그 위치가 있습니다. 날카로운 안쪽 모서리, 고정한
  면의 가장자리, 두 재료가 만나는 모서리에서는 메시를 줄일수록 한없이 커집니다. 정확한 값이 무한대이기 때문입니다. 그런 곳에서는
  읽지 마십시오.
- **면이 휠 수 없는 때.** 메시가 너무 거칠면 요소가 접히므로, 그 면 전체를 곧은 변으로 되돌립니다. 기록에 그런 면의 목록이 있습니다.
  그 면에 조건이 있으면 실행은 `CAD_ELEMENT_SHAPE`로 멈추고, 써 볼 곡면 허용 오차를 알려 줍니다.
- **비용.** 잰 부품에서 풀이 시간은 곧은 변의 0.8~1.6배였고, 모양이 나쁜 요소가 있는 메시 하나에서는 2.3배였습니다.
- **Studio의 선택.** 구조와 열-구조 스터디의 *요소* 상자에, 2차를 고르면 *둥근 면을 따라 모서리 휘기*가 더해집니다.
  그 안내는 휘어진 모서리가 도움이 되는 곳, 원이 12조각이 되게 곡면 허용 오차를 줄 것, 위의 부품에서 잰 비용, 메시가 너무
  거친 면은 곧은 모서리로 남는다는 것을 알립니다. 곧은 모서리의 스터디에서 조건이 있는 곡면이 있으면 그 면에 대한 안내 아래에
  이 선택을 권합니다. 1차로 되돌리면 키가 지워지고, 두 구조 종류 사이를 바꾸면 남습니다.
- **Studio에서.** 실행 결과는 모서리가 둥근 면을 따른다는 것, 모든 요소가 유효하도록 옮긴 안쪽 꼭짓점과 모서리 절점의
  수(이미 유효한 메시에서는 없음), 남은 가장 작은 야코비안을 알립니다. 기록에 곧은 변으로 남은 면이 있으면, 경고가 그
  수와 그 가까이의 결과는 곧은 요소의 결과라는 것을 알립니다. 면마다 곧게 남은 부분(면 전체 또는 삼각형 몇 개)과 까닭
  (요소가 접힘, CAD가 정확한 점을 주지 않음, 곧게 남은 면 옆)을 보이고, **보기**는 모델에서 그 면을 고르며, 접촉면은 두
  바디의 이름으로 부릅니다. 바디 표에는 요소 평균 옆에 *절점에서 읽은 최대 폰 미제스*와 그 위치가 더해집니다(곧은
  모서리에서도, 아래 참고). `CAD_ELEMENT_SHAPE`로 거부된 실행은 그 면과 다시 실행할 곡면
  허용 오차를 알립니다. Studio는 기록의 `straight_faces`, `moved`, `edge_nodes_m`을 키가 있는 스터디에서만
  읽으며, 키가 없는 스터디의 기록에 그중 하나가 있으면 거부합니다.

2차에서 패널은 보이는 메시에서 이 스터디가 드는
비용을 알립니다. 1차 개수 대신 약 몇 개의 미지수인지(절점마다 셋, 모서리 절점은 오일러 관계로 메시의 절점 수와 사면체
수와 경계 삼각형 수의 절반을 더하고 1을 뺀 값이며 바디 하나에서는 정확함), 열-구조 스터디는 열해석의 개수도 함께, 그리고 직접 솔버의 시간과 메모리는 개수보다 훨씬 빨리 늘어난다는 것
(2차 미지수 약 70,000개의 풀이에 283 s, 4.8 GB가 들었음), 미지수가 76,000개를 넘으면 반복 솔버만 쓰며 수렴하지
못할 수 있다는 것입니다. 메시가 없으면 비율(약 7~8배)을 보입니다. 조건이 있는 곡면도 이름으로 밝힙니다. 2차에서도
그 요소의 면은 평평하므로, 그 가까이의 응력은 메시가 곡면을 따르는 것보다 빨리 수렴하지 않습니다. `CAD_ELEMENT_ORDER`로
거부된 실행은 이유에 따라 무엇을 바꿀지와 함께 알립니다. 온도가 과도 열이나 줄 발열 스터디에서 오는 경우(또는 열탄성
발열이 켜진 경우), 어느 바디의 영률이나 열팽창 계수가 표인 경우, 열과 구조의 메시가 다른 경우입니다. 1차에서 구조
결과는 표의 응력이 사면체마다의 평균(절점의 최댓값이 아님)이라고 알립니다. 2차 실행(버전 16 15.5절)은 응력을 절점에서
읽습니다. 그 표면은 `stress_reading` `"nodal_average"`를 적고, 색은 각 꼭짓점에서 그 바디의 요소들의 응력을 평균한 값이며(두
바디를 함께 평균하지 않음), 색 막대는 표에서 절점에서 읽은 최댓값과 최솟값에서 끝나 표와 막대가 맞습니다. 바디 표는 바디마다
최대 폰 미제스와 주응력 범위를 요소 평균과 절점에서 읽은 값으로 함께 적고 최댓값의 위치를 적으며, 응력 지도의 이름에는
*(절점에서 읽음)*이 붙습니다. 키가 없는 이전 2차 기록은 전처럼(요소 평균) 읽습니다. 표의 최대 폰 미제스가 세 방향 모두
고정한 면의 윤곽에 있으면(`held_edge_maxima`, 26절) 결과 옆 한 줄이 그렇다고 알리고 지지 조건을 적습니다: *가장 큰 응력이
고정한 면(bc5)의 가장자리에 있습니다. 이곳의 값은 메시를 줄여도 한 값에 모이지 않을 수 있으니, 떨어진 곳의 응력도 함께
보세요.* 경고가 아니라 안내이며, 거의 납작한 요소의 경고 다음에 옵니다. 키가 없는 기록은 아무것도 알리지 않습니다. 절점에서
읽은 실행을 그렇지 않은 실행(이전 기록이나 1차 실행)과 비교하면 두 실행의 폰 미제스를 모두 요소 평균으로 비교하고 그렇다고
알립니다.

2차 스터디의 **크기 추정**은 서버가 센 수를 더합니다(추정 키 `element_order`, `quadratic_nodes`,
`unknowns`, `limits.unknowns`): *2차 요소: 미지수 약 74,175개(꼭짓점 말고 모서리 절점 약 24,725개), 한도 820,000개.*
거부 세 가지를 영어와 한국어로 알립니다. 메시를 만들기 전에는 `CAD_MESH_LIMIT`의 이유 `unknowns`가 한도를 넘는
추정 미지수를 알립니다. 메시를 만든 뒤에는 `CAD_RESULT_LIMIT`의 이유 `unknowns`가 메시의 미지수를 알립니다. 반복
풀이가 받아들여지지 않았고 직접 풀면 메모리 한도를 넘는 2차 풀이는 `CAD_STRUCTURE`의 이유 `unsolved`로, 미지수와
직접 풀이의 메모리와 한도를 알립니다(이전 서버는 대신 직접 솔버의 한도를 주었고, 그것도 문장으로 알립니다). 모두 메시 크기를 키우거나 요소 차수를 1로 하라고 알립니다. 작은 형상이 메시를 정하고 있으면 크기를 키워도 거의
바뀌지 않습니다. 추정의 사면체 수가 목표 크기만으로 나오는 수의 두 배 이상이면(거부의 `tetrahedra`와
`volume_tetrahedra`) 그런 경우입니다. 그때 `CAD_MESH_LIMIT`(`unknowns`, `elements`)은 두 수와 함께 그렇다고 알리고,
대신 **작은 형상 지우기**(또는 요소 차수 1)를 권합니다.

요소 한도 거부([버전 16 21절](cad_document_v16.md#21-요소-한도-거부의-수))는 셈이 한도를 넘은 뒤 멈췄으면 **적어도**라고
말합니다. 곡면의 작은 형상이 메시를 정하면(셈의 다섯에 하나 이상이 곡면에서 나오면) 메시 크기를 키워도 거의 바뀌지
않고 곡선 허용오차를 키우면 줄어든다고 말하며, 지금 값의 두 배를 예로 듭니다. 그러면 작은 필렛이 더 적은 조각으로 나뉘어
그 안의 최대 응력이 낮게 나옵니다. 목표 크기나 얇은 벽이 메시를 정하면 크기를 키우라고 말합니다: 평평한 250 × 250 × 1 mm
판은 1 mm에서 허용오차와 상관없이 한도를 넘고, 1.2 mm에서는 들어갑니다. 몫이 다섯에 하나에 조금 못 미치는 곡면 부품도 그
문장을 읽고, 허용오차 말은 듣지 못합니다. 그보다 먼저, CAD 작업기는 모든 바디를 합쳐 표면 삼각형을 300,000개까지만
나눕니다. 그것을 넘으면 나누기를 멈춘 때의 수를 **적어도**로 말하며 메시를 거부하고, 크기나 곡선 허용오차를 키우면 줄어듭니다
([버전 16 21.1절](cad_document_v16.md#211-샘플링의-표면-삼각형-한도)). 곡면에 비해 너무 작은 메시 크기 조건은 샘플링 전에 거부됩니다: 거부는 그 조건과 그 면에 필요한 최소 삼각형 수를 알리며, 실행의 크기나 곡선 허용오차가 아니라 그 조건의 크기를 키워야만 줄어듭니다. 요소 한도 거부는 수를
주지 않습니다: 추정이 그럴 만큼 메시에 가깝지 않습니다. [버전 16 21.3절](cad_document_v16.md#213-사면체를-세는-식) 전의 식으로는 10 × 10 × 100 mm 막대에서 메시의 사면체는 추정의 0.81배, NIST
CTC-04의 7.5 mm에서 1.25배, 패키지 400개가 있는 200 × 200 × 2 mm 기판에서 1.39배였습니다. NIST 부품 셋을 그때의 한도
600,000개 밑으로 내린 것(1차, 그 전의 식으로 셈):

| 부품 | 추정 | 곡선 허용오차 0.2 mm | 구멍·필렛·모따기 지우기 | 메시 크기 1.5배 |
|---|---|---|---|---|
| CTC-04 rd | 630,402 | 344,329 | 304,195, 메시 289,258개 | 687,848, 늘어남 |
| CTC-02 e2 | 988,750 | 540,525 | 613,489, 여전히 거부 | 1,097,443, 늘어남 |
| CTC-02 rc | 1,002,275 | 549,277 | 624,574, 여전히 거부 | 시험하지 않음 |

메시를 만들기 전에 설정을 시험하려면 목표 요소 크기나 곡선 허용오차를 바꾸고 **사면체 세기**를 누르세요
([버전 16 21.2절](cad_document_v16.md#212-메시-전의-셈)). 그 줄은 한도에 견준 센 수, **약** N(또는 **적어도** N)을
말합니다. 센 수에 안전 배수 1.86을 곱해도 한도 안일 때만 **요소 한도 안에 들 것으로 봅니다**라고 하고,
그 밖에는 요소 한도를 넘을 수 있다고 합니다. 메시 생성 시간, 메시 품질, 실행의 메모리는 실행할 때만 검사합니다. 세기는 메시처럼 CAD 작업기를 기다리며, 멈출 수 있습니다.

한도를 넘은 셈은 더 큰 크기가 맞으면 해 볼 크기를 알려 줍니다: 서버가 더 큰 크기를 세 개까지 세어, 1.86배를 해도
한도 안인 첫 크기를 알려 주고([21.4절](cad_document_v16.md#214-해-볼-크기-메시-생성기의-상한-메모리-거부)), **N mm
쓰기**가 그 값을 크기 칸에 넣습니다. 셈이 20초를 넘기면 찾기를 멈추므로, 표면을 샘플링하는 데 더 오래 걸리는 부품에서는
셈 한 번 뒤에 크기 없이 거부합니다. 곡면이 셈을 정하면 크기를 키워도 거의 바뀌지
않으므로 크기를 알리지 않고, 대신 더 큰 곡선 허용오차를 알립니다. 서버가 허용오차를 세었으면(같은 20초 안에 세 개까지)
그 줄은 그 허용오차와 셈을 알리고, 그 셈이 1.86배를 해도 맞는지, 한도 안일 뿐이라 메시가 넘을 수 있는지, 더 큰 허용오차의
대가를 말합니다: 곡면을 그만큼까지 벗어나는 현으로 나누므로 둥근 모서리가 거칠어지고, 구멍이나 필렛의 반지름이 그만큼까지
달라지며, 작은 필렛 안의 최대 응력이 낮게 나옵니다. **곡선 허용오차 N mm 쓰기**는 **N mm 쓰기**가 크기를 넣듯 그 값을 곡선
허용오차 칸에 넣습니다. 그 칸은 모델이 아니라 실행의 설정이므로 실행 취소 단계가 되지 않으며, 직접 하기 전에는 아무것도
메시하거나 실행하지 않습니다. 서버가 알린 허용오차가 없으면 요소 한도 거부처럼 지금의 두 배인 허용오차를 알립니다.
*넘을 수 있다*도 같은 안내를 받고, 메시를 만들어 보면 확실히 알 수 있다고 말합니다. 메시 생성기 자신의 메시 후 거부와 실행이나 추정의
메모리 거부도 같은 규칙을 따르므로, 곡선 허용오차나 정리만 셈을 줄이는 곳에서 더는 "크기를 키우세요"라고 하지 않습니다.
거의 납작한 사면체 때문에 거부된 메시나 제한 시간을 넘긴 메시 생성은, 서버가 그렇다고 할 때(`smaller_size`,
[21.5절](cad_document_v16.md)) *N mm보다 작은 메시 크기도 해 볼 만합니다*로 끝날 수 있습니다. N은 거부된 크기입니다.
크기를 정해 주지 않고 메시가 된다고도 하지 않습니다: 거부에 담긴 것만으로는 크기를 고를 수 없기 때문입니다.

열·전기 실행은 구조가 든 실행보다 큰 메시를 받으며([24절](cad_document_v16.md#24-실행의-종류에-따른-요소-한도)), 그 줄은 셈을
그 한도에 견줍니다. 셈이 한도를 조금 넘으면 셈은 어림이므로 그래도 메시를 만들어 본다고 말하고, 메시가 한도를 넘으면 메시
생성 시간이 지난 뒤 거부됩니다. 셈의 1.86배가 구조 실행의 한도를 넘으면 그 줄은 그런 실행에 무엇을 뜻하는지 덧붙입니다:
서버가 그런 실행에 찾은 크기를 알리고 **구조 실행에 N mm 쓰기**가 그 값을 넣거나, 이미 알린 크기가 그런 실행에도 맞다고
말합니다. 곡면이 셈을 정하면 서버가 그런 실행에 찾은 곡선 허용오차를 **구조 실행에 곡선 허용오차 N mm 쓰기**와 함께
알리거나, 이미 알린 허용오차가 그런 실행에도 맞다고 말합니다. 구조 실행이 받는 것보다 사면체가 많은 메시는 그 수 아래에 열·전기 실행에만 쓰인다고 말합니다. 그 메시로 하는
구조·열-구조 스터디는 거부되고 메시는 보관되며, 거부는 그 스터디에 더 큰 크기를 쓰라고 합니다.

### 스터디별 메시(버전 15)

CAD 문서 버전 15([계약](cad_document_v15.md))에서는 스터디가 자신의 메시 설정을 가질 수 있어, 한 실행의 두
스터디나 한 스터디의 두 부분을 서로 다른 크기로 메시할 수 있고, 그 메시들 사이에 장을 옮깁니다. Studio에 들어 있습니다.
스터디 편집기는 스터디에 자신의 **메시**, **전기 메시**, **열 메시** 설정을 줄 수 있고(빈 칸은 실행의 설정을 따름),
여러 메시의 실행 결과는 쓴 메시들과 그 사이의 장 옮기기(장, 방법, 원본 메시 밖의 절점, 보존 투영이면 다시 맞추기
전후의 합)를 보이며, 다른 메시에 지킨 지도는 온도 보기에 보입니다.

**스터디의 메시 설정.** 스터디 편집기에는 훑기(점마다 실행하는 스터디의 설정을 씀)를 뺀 모든 종류에 *메시*
필드 묶음이 있고, 줄 발열 스터디의 전기 부분에는 *전기 메시*, 열 스터디가 없는 열-구조 스터디에는 *열 메시*가
있습니다(열 스터디가 있으면 그 스터디의 설정을 씁니다). 각각 요소 크기와 곡선 허용 오차를 받으며, 빈 칸은 자리
표시자로 보이는 실행의 메시 설정을 씁니다. 적용하면 준 칸을 쓰고 비운 묶음은 지웁니다. 종류를 바꾸거나 열 스터디를
고르면 그 스터디가 더 이상 쓰지 않는 설정은 빠집니다. 묶음 아래 줄은 실행의 각 부분이 메시할 설정과 그 출처를
보여 줍니다. 예: "메시: 전기 h 0.5 mm (스터디) · 열 h 1 mm (스터디), 곡선 허용 오차 0.1 mm (실행)". 다른
스터디의 설정으로 메시하는 부분은 그 스터디를 밝힙니다.

**여러 메시의 추정.** 스터디의 부분들이 서로 다른 설정으로 메시하면 추정의 크기는 가장 큰 메시의 것이며, Studio는
각 메시의 부분, h, 정한 경우 곡선 허용 오차, 사면체와 절점 수를 덧붙입니다. 메시가 하나인 스터디는 버전 14의
추정과 같습니다.

**실행의 메시와 전달.** 여러 메시로 푼 실행은 결과 아래에 쓴 메시(부분, 요소 크기, 곡선 허용 오차, 절점과 사면체
수. 스터디 자체 메시는 위 지도가 놓인 메시입니다)와 메시 사이에 옮긴 각 장을 보입니다. 장, 메시, 방법, 그리고 대상
절점 가운데 원본 메시 밖에 놓인 수와 거리입니다. 보존 투영은 재조정 전후의 바디별·전체 합과 원본 대비 두 상대 오차를
덧붙입니다. 과도 또는 연성 실행은 옮긴 횟수와 모든 전달에서의 최대 거리와 오차를 덧붙이며, 보이는 값은 마지막
전달의 것입니다. 다른 메시에 저장된 지도(줄 실행의 전기 메시 전위, 열-구조 실행의 열 메시 온도)는 따로 지도 목록이
있습니다. 거기서 고른 지도는 스터디 지도처럼 결과 머리줄 아래 그래픽 보기에 그립니다. 메시가 하나인 실행에는 이것이 없습니다.

**실행이 재사용한 것.** 서버가 이전 실행의 단계를 재사용했으면([단계 7d-2](cad_stage7d2.md)), 실행 시간 다음에
한 줄이 붙습니다. 예: "2단계 재사용 (계산 당시 91.5초) · 1단계 다시 계산". 그 아래 접힌 목록이 있습니다. 목록에는
보관된 결과에서 가져온 단계(메시는 그 부분, 풀이와 분해는 물리 부분, 전달은 장과 메시로 이름을 붙임)와 각 단계를
계산할 때 걸린 시간이 있습니다. 이 실행에서 계산한 단계에는 까닭이 붙습니다: 그 키로 보관된 결과가 없음, 앞
단계를 다시 계산함, 보관된 결과가 검사를 통과하지 못함, 보관하지 않는 단계, 재사용하지 않도록 요청한 실행.
보관하지 않는 단계(다른 단계가 읽지 않는 실행의 마지막 풀이와 연성 반복)는 편집과 상관없이 매 실행 계산합니다.
한 줄 요약은 이것을 따로 셉니다("매 실행 계산: 1단계"). 그런 단계만 계산한 실행은 편집 여부와 상관없이 예를 들어
"1단계 재사용 (계산 당시 1.3초) · 매 실행 계산: 1단계"로 보입니다. 시간은 그 단계를 계산했을 때 든 시간이며, 측정한 절약 시간이 아닙니다. 훑기는 표에 점마다 재사용을
보입니다. **스터디 실행** 옆의 **재사용 없이 실행**은 아무것도 재사용하지 않고 스터디를 실행합니다. 재사용한 것이
있는 현재 모델의 실행은 목록에 **재사용 없이 다시 실행**이 있습니다. 재사용은 측정한 비용 밖의 기록을 바꾸지
않으므로, 두 기록은 비교에서 같게 나옵니다.

**거부.** Studio는 버전 15의 거부를 코드, 매개변수, 경로로 영어·한국어 문장으로 만듭니다.

- 그 종류의 스터디가 쓰지 않는 `mesh`, `electric_mesh`, `heat_mesh`(점마다 실행하는 스터디의 설정을 쓰는 훑기의 모든 메시 설정, 줄 발열 스터디가 아닌 곳의 전기 메시,
  열-구조 스터디가 아닌 곳의 열 메시, 또는 자신의 설정으로 메시를 만드는 열 스터디가 있는 열-구조 스터디의 열
  메시), 요소 크기와 곡선 허용 오차 밖의 키, 수가 아닌 값, 실행 범위 밖의 값(요소 크기는 0 mm 초과이고 그 메시가
  쓰는 곡선 허용 오차(자신의 값 또는 실행의 값) 이상, 곡선 허용 오차는 0 mm 초과이고 그 메시의 요소 크기 이하);
- `CAD_TRANSFER`: 한 부분의 메시에서 다른 부분의 메시로 장(온도, 줄 발열, 열탄성 발열)을 옮기지 못한 경우로,
  절점이 원본 메시 밖으로 계약의 한도보다 멀리 떨어진 때입니다. 절점, 거리, 한도를 밝히고 두 부분에 같은 메시
  설정을 주거나 더 성긴 쪽의 곡선 허용 오차를 줄이라고 권합니다. 또는 두 메시가 같은 몸체를 담고 있지 않은
  경우입니다.

### 온도 표와 연성 해석(버전 14)

**상태: Studio에 들어 있음(7b단계).** [버전 14](cad_document_v14.md)는 재료의 전기 전도율, 영률, 열팽창 계수를
온도에 대한 표로 주고, 전기·열·구조 해석을 온도로 연성합니다.

**온도 표.** 버전 14 모델의 *재료*에서 전기 전도율, 영률, 열팽창 계수마다 *표…*(속성이 표이면 *표 편집*)가
있습니다. 편집기는 K 단위 온도와 값의 격자로, *행 추가*와 행마다 삭제 단추(최소 두 행)가 있고, 점 사이를
선형으로 잇는 표 그래프를 보여 줍니다. *표 적용*은 표를 하나의 기록 항목으로 설정하고, *수 사용*은 표를 첫
값으로 바꿉니다. 빈 행은 빼고, 수가 아닌 칸은 적용 전에 행 번호로 알립니다. 나머지(점 2~64개, 1~5000 K에서
커지는 온도, 속성 범위 안의 값)는 리더가 검사합니다. 표인 속성은 칸에 수를 보이지 않으며, 재료의 다른 속성에
대한 *적용*은 표를 그대로 둡니다. 표 밖의 온도는 해석할 때 외삽하지 않고 거부합니다.

**연성.** 버전 14 모델의 줄 발열·열-구조 스터디에는 *연성*이 있습니다. 연성 해석의 온도 허용 오차(K), 반복
한도, 완화 계수와, 열-구조 스터디에서는 구조의 변형률을 과도 열해석으로 되돌리는 *열탄성 발열*입니다. 빈 칸은
기본값(1e-6 K, 반복 50회, 완화 계수 1)을 쓰고, 기본값인 항목은 쓰지 않으며, *적용*은 스터디의 다른 변경과 함께
기록합니다. Studio는 연성이 효과 없는 곳을 알립니다. 쓰이는 재료에 전도율 표가 없는 줄 발열 스터디는 연성 없이
풀고(연성은 나중에 더할 표를 위해 남겨 둡니다), 정상 열 위의 열탄성 발열은 0입니다.

**결과.** 연성 실행(`cad-joule-v3`, `cad-structural-v3`)은 *결과*에 반복 이력을 보여 줍니다. 정상 실행은 반복마다
온도 변화와 전도율 또는 변위 변화를, 과도 실행은 시간 단계마다 반복 수와 마지막 변화를 보이고, 반복 몇 번이
걸렸는지 한 줄로 알립니다. 연성 줄 발열 스터디 위의 구조 실행은 전기 고리의 이력을 먼저 보입니다. 과도 연성 실행의 *이 시각의 바디*에는 보이는 시각에서 끝나는 단계의 바디별 줄 발열(과 열탄성 발열)이 더해집니다. 열탄성
발열이 있으면 바디마다 시간 단계별 열탄성 발열(마지막, 최소, 최대)을 보이고, 표가 있는 구조 실행은 사면체의
열변형률 범위를 알립니다. 이 기록은 버전 13의 같은 계열로 읽으므로 온도, 장, 내보내기, 요약은 전과 같이
보이며, 연성 기록은 다른 연성 기록과만 비교합니다. 열탄성 발열이 있는 열-구조 실행은 열 스터디의 저장 시각마다 구조를 남기므로, 지도에
끝 시각에서 시작하는 *시각* 슬라이더가 있고 범례의 응력 범위는 모든 시각에 걸쳐 시각끼리 색을 비교할 수 있습니다.

**추정.** 연성 실행 전 추정 시간은 보통 반복 수(정상 연성 줄 발열 실행 8회, 다른 정상 실행 5회, 과도 실행은 시간 단계마다 열탄성 실행 6회, 연성 줄 발열 실행이나 열 연구가 연성 줄 발열인 열탄성 실행 9회. 횟수는 추정 경로가 줍니다) 기준이며, Studio는
스터디의 반복 한도일 때의 시간을 덧붙입니다. 연성 점이 있는 훑기는 모든 점에 대해 그 최악 시간을 알립니다.
메시 하나의 1차 열탄성 실행은 영률과 열팽창 계수에 온도 표가 없고 Joule 발열이 없으면 구조를 한 번만 분해하며, 시간도 그렇게 셉니다. 추정의 말대로 센 수의
1.2배에서 세고, 시간 단계가 많을수록 늘어납니다.
추정 경로의 참고 메모리가 추정 메모리보다 크면(연성 실행은 부분들을 한꺼번에 들고, 직접 풀이기는 조밀한 몸체에서
더 많이 채웁니다) Studio는 그것을 참고로 덧붙입니다: "풀이 중에는 약 N MB까지 쓸 수 있습니다". 큰 전기 부분의
수치는 분해할 때의 것입니다. 분해가 오래 걸리는 것은 [반복으로 풀어](../galerkin/electric_steady3d.md#반복으로-풀기) 훨씬 적게 씁니다(사면체 172,127개의 정육면체에서 302 MB). 위처럼 구조를 한 번만 분해하는
열탄성 실행은 대개 추정 자체의 메모리 안에 머물러 덧붙이는 것이 없고, 저장하는 시각이 많으면 넘을 수 있습니다. 추정 경로가 풀이 방법마다의 수치
(`memory_iterative_mb`와 `memory_factor_mb`, [계약 15.6절](cad_document_v16.md#156-크기와-메모리))를 주면 Studio는 둘을 나누어 알립니다.
반복의 수치는 반복이 받아들여질 때 예상되는 사용량이고, 인수분해의 수치는 "약 N MB"이거나, 메모리 한도와 같으면 "한도 안에서
인수분해될 때 N MB까지이며, 흔히 그보다 훨씬 적습니다"입니다. 이는 상한입니다. 2차 미지수 215,000개의 부품이 상한 8,192 MB에서
1.7 GB를 썼습니다. 실행을 거부하는 것은 추정 자체의 메모리뿐입니다.
2차의 구조와 열-구조 스터디에서는 Studio가 같은 스터디를 1차로 한 번 더 추정 경로에 묻고, 그 답의 메모리와 시간을 덧붙입니다:
"1차이면 약 N MB, T초입니다", 또는 1차로도 거부된다는 것. 2차 실행이 한도(`CAD_MESH_LIMIT`, 미지수나 메모리가 너무 많음)로 거부되고
1차는 거부되지 않으면, **1차로 풀기**가 스터디를 1차로 바꿉니다(실행 취소 한 번으로 되돌림, 휘어진 스터디는 휘어진 변도 함께
지워짐). 거부의 문구와 코드는 그대로입니다. 모든 수치는 추정 경로의 것입니다.

**새 구조 스터디가 시작하는 차수([버전 16 29절](cad_document_v16.md)).** 1차 요소는 덜 휘므로, **스터디 추가**는 버전 16
부품의 구조 스터디를 2차(`element_order` 2, 곧은 변)로 씁니다. 열-구조 스터디와 조립체의 스터디는 전처럼 1차로
시작합니다(Studio는 여는 모델을 모두 버전 16으로 저장하므로, 그 전 버전으로 들어온 모델도 새 규칙을 따릅니다. 이미 있는 스터디는 차수를 지킵니다). 무언가 정하기 전까지 실행 칸은 *맞으면 2차: 첫 추정이나 첫 실행이 정합니다.*라고 알립니다(이것은 페이지에만
있습니다: 다시 읽기, 문서를 다시 열기, 브라우저 복구로 되살리기는 그 차수를 사용자의 것으로 만듭니다). 첫 **크기 추정**이나,
먼저 추정하는 첫 **스터디 실행**(*먼저 추정하는 중…*, 상태 줄에 **멈추기**)은 2차로 묻고, 그것이 거부되면 1차로 묻습니다.
2차가 한도(요소가 너무 많음, 미지수가 너무 많음, 메모리가 너무 많음)를 넘거나 실행을 멈추는 900초보다 오래 걸리고 1차는
맞으면, 스터디는 그것만의 편집 하나로 1차가 되며 **실행 취소**로 되돌립니다. 실행 칸은 어느 이유였는지
수치와 함께, 그리고 1차 결과는 굽힘에서 크게 뻣뻣할 수 있고 응력이 낮게 나올 수 있다고 알립니다(*1차로 정했습니다: 2차 요소로는
미지수가 약 1,562,552개로 풀이기가 받는 820,000개를 넘습니다. …*). 첫 실행은 그다음 편집된 스터디로 실행됩니다. 두 차수가
모두 거부되면 아무것도 정하지 않고 다음 추정이 정합니다. 구조 스터디의 영률 표가 그렇습니다: 그 스터디는 표를 읽을 온도를 풀지 않습니다. 첫 실행의 추정 중 **멈추기**는 실행을 시작하지 않고 아무것도 정하지
않습니다. 다른 까닭(연결, 작업기의 시간)으로 실패한 추정은 아무것도 정하지 않고 실행은 2차로 시작합니다. 정한 뒤에는 차수를
말없이 바꾸지 않습니다: 나중에 크기를 줄이면 전처럼 2차로 거부되며 **1차로 풀기**가 나오고, 메시에서 거부된 2차
실행(`CAD_RESULT_LIMIT`, 미지수나 메모리가 너무 많음)도 실행 아래에 그 버튼을 냅니다. 아무것도 정하기 전에 스터디의 종류를
바꾸면 새로 시작합니다: 열-구조는 차수를 지우고, 구조는 다시 2차를 씁니다. 두 컴퓨터가 새 스터디에 다른 차수를 정할 수
있습니다(시간은 PyAMG 설치 여부에, 메모리 한도는 컴퓨터의 메모리에 따름). 그러면 문서가 어느 차수인지 말하며, 그 차수에서는 두 곳에서 같은 계를 풉니다.

**시간 경고.** 추정 시간 때문에 거부하는 일은 없습니다. 보통 시간이 스터디 시간 한도(900초)를 넘으면 Studio는
추정 아래에 경고를 보입니다. 그 시간과 한도, 연성 스터디이면 보통 반복 수를 밝히고 더 성긴 메시를 권합니다. 연성이 없는 스터디의 시간은 추정 문장처럼 위쪽 값이어서 경고가 *시간은 많아야 약 931초로, 연구 시간 한도 900초를 넘습니다*로 읽히고, 연성 스터디의 시간은 보통 반복 수 기준이어서 보통 시간이라 부릅니다.
훑기에서는 시간이 한도를 넘는 점을 밝히고 그 가운데 가장 긴 시간을 알리며, 모든 점을 합한 시간에는 한도가 없습니다. 경고는 *실행*을 막지 않으며,
더 오래 걸리는 실행은 한도에서 멈춥니다. 최악 시간이 한도를 넘는 것은 추정 문장에만 나옵니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다.

- **표.** 수도 아니고 점 2~64개의 `kelvin`, `values` 순서 표도 아닌 값, 수가 아닌 점, 1~5000 K 밖이거나
  앞 점보다 크지 않은 온도, 속성의 범위 밖 값은 재료, 속성, 점으로 이름합니다.
- **연성.** 연성을 쓰지 않는 스터디 종류의 연성, 그 종류가 쓰지 않는 항목, 형식이 틀리거나 범위(온도 허용
  오차 1e-12~1 K, 반복 한도 1~200, 완화 계수 0 초과 1 이하) 밖인 항목은 스터디와 항목으로 이름합니다.
- **해석.** 표 밖 온도에 이르면 바디, 온도, 표의 범위를 알리고 외삽하지 않는다고 말합니다. 온도를 풀지 않는
  스터디의 표는 스터디를 이름합니다. 열팽창 계수 표 밖의 기준 온도는 그렇다고 알립니다. 수렴하지 않은 연성
  해석은 반복 수와 마지막 변화를(과도 해석이면 시간 단계도) 알립니다. 양수가 아닌 변형률 일정 열용량은 바디와
  찾은 값을 알립니다.

### 조립체(버전 13)

상태: Studio에 들어 있음(7a단계). 메시와 실행, STEP 파일의 조립체 트리를 조립체로 열기([버전 16](cad_document_v16.md) 4.2절), 열린 조립체에 파일 더하기(27절)도 들어 있습니다. [버전 13 계약](cad_document_v13.md)은 조립체를 더합니다: 부품 정의의 인스턴스를 각각
강체 운동으로 놓고 `fixed`, `mate`, `concentric` 구속으로 자리를 정하며, 재료·조건·접촉은 인스턴스마다 둡니다.

**조립체에 파일 더하기(버전 16 27절).** 조립체가 열려 있으면 **파일 › CAD 파일 가져오기…**(또는 *인스턴스 추가* 옆
**파일에서 부품 추가…**)가 STEP·IGES 파일을 실행 취소 한 단계로 그 조립체에 더합니다. 조립체 트리가 있는 파일은 *파일의
부품을 이 조립체에 더하기*를 내놓으며, 그 부품 정의와 인스턴스를 각각 파일이 놓은 자리에 둡니다. 트리가 없으면 고른
솔리드가 파일이 그린 자리에서 새 부품 정의 하나가 되며, 부품 가져오기처럼 솔리드마다 수리나 받아들이기를 고를 수 있습니다. 새 인스턴스는 각각 고정 구속으로 붙잡히며, 고정 구속은 자리를
붙잡을 뿐 구조 해석의 지지가 아닙니다. 메이트로 배치하려면 그 구속을 지우세요. 파일의 내용은 한 번만 보관합니다. 같은
파일을 다시 더하면 이미 만든 부품 정의의 인스턴스가 생기고, 같은 부품의 인스턴스에 정확히 겹칠 인스턴스는 x 방향으로 그
너비의 1.1배만큼 옆에 두고 그 자리도 차 있으면 같은 간격만큼 더 옮기며(세 번째 사본은 두 번째를 지나 놓입니다), 알림이 그 거리를 적습니다. 조립체에 둘러싼 영역이 있으면 그것은 제 부품만 둘러싸므로 알림이 그
이름을 적습니다. 부품이 열려 있으면 *이 부품과 파일을 새 조립체로*가 새 모델을 엽니다: 지금의 부품을 조립체로 하고, 파일의 부품을
실행 취소 한 단계로 더하며, 실행 취소하면 새 조립체에 부품만 남습니다. 배치가 거울상이거나 크기를 바꾸는 경우, 파일이 모두 10 MiB를 넘는 경우, 조립체가 한도(인스턴스
64개, 부품 정의 32개, 바디 256개)를 넘는 경우에는 아무것도 읽기 전에 더한 뒤의 개수와 함께 거부합니다.

**인스턴스와 구속.** 조립체를 열면 기능 트리 대신 조립체 패널이, 3D 보기에는 배치된 바디가(면 목록은 *left · 면 166 · z = 5 mm 평면*처럼 각 면의 인스턴스를 이름으로 먼저 듭니다. 고르면 인스턴스와 면을
이름함), 바디 목록에는 인스턴스 바디마다 부품 설정을 자기 설정으로 덮어쓴 값이 나옵니다. 바디 목록, *보이는 바디* 선택, 결과 표는 인스턴스 바디를 인스턴스 이름 먼저, 괄호 안에 ID를 붙여 *left (inst3:body2)*처럼 부릅니다. 저장, 내보내기, 맞추기에는 ID만 씁니다. 검사기가 인스턴스(이름이나 ID, 부품, 말로 쓴 배치, 같은 부품을 쓰는 다른
인스턴스)를 보여 주고 부품의 *인스턴스 추가*와 *삭제*를 제공합니다. 고른 인스턴스의 배치는 모델 단위의 이동과 축 둘레
회전(도)으로 편집하며 한 가지 형태로 씁니다(z축 둘레 270°는 −z축 둘레 90°로). 그 뒤 조립체를 다시 풀어 자유로운
움직임만 바뀝니다(구속이 이동을 모두 되돌리면 움직인 것이 없다고 알립니다). 목록에서 인스턴스를 누르면 이 편집의 대상으로 고릅니다. *길이 단위*는 조립체 전체의 단위를 한 번의 편집으로 바꿉니다. 모든 부품의 길이, 인스턴스 이동, 맞댐 간격이 함께 바뀝니다. 면 참조와 조건은 그대로 남습니다. *부품 교체*(새 부품의 같은 이름 면을 후보로 제시. 작업기의 마지막 응답에서, 아직 인스턴스가 없는 부품이면 그 부품 정의만 따로 재생해서 찾음)와 *부품 복제*는 고른 인스턴스에 적용되며, 부품을 편집하기 전에 Studio가 바뀔 인스턴스를
모두 이름합니다. *조립 구속*은 `fixed`, `mate`(간격과 함께), `concentric` 구속을 보여 줍니다. 맞댐과 동심 구속은
보기에서 고른 두 면(서로 다른 인스턴스에 있어야 함)을, `fixed`는 고른 인스턴스를 받습니다. 목록 아래에 풀이의 진단을
보여 주고, 부품 편집이나 교체 뒤 확인할 면을 이유와 후보와 함께 보여 주고, 각 항목은 *고른 면 사용*으로 정합니다. Studio는 면을 대신 고르지 않습니다.

**교체 뒤의 접촉(7c단계).** *부품 교체*와, 모델이 담은 STEP 파일마다 있는 *교체…*(조립체에서는 그 부품 정의의
부품 편집을 거침)는 교체 전후의 접촉 쌍을 기하로 맞춥니다. 작업기가 접촉마다 패치를 주고(작업기 프로토콜 10), 쌍마다
유지·다시 연결·바뀜·모호함·새로 생김·사라짐 중 하나로, 다음 실행이 쓸 상태와 전후 넓이와 함께 적습니다. 다시 연결된
쌍은 새 몸체 ID로 `separated` 상태를 같은 이력 항목에서 이어받습니다. 바뀜과 모호함 행이 먼저 오고 행마다 *분리 유지*와
*접합*을 고를 수 있습니다. 문서를 열 때 두 몸체가 더는 닿지 않는 경계면 항목은 효과 없음(inert)으로 *제거*와 함께
적습니다. 확인하지 않은 행이 있는 동안 스터디 패널과 정상 열해석 실행은 각 쌍이 쓸 상태를 적은
`CAD_CONTACT_UNCONFIRMED`를 보입니다. 실행을 막지 않으며, 실행 기록은 그 쌍을 `unconfirmed_contacts`에 남기고
결과가 이를 보여 줍니다. 확인하지 않은 행이 있으면 저장 전에 묻습니다. *교체…*가 파일을 바꾸기 전에 Studio는 두
텍스트를 나열하고 모든 가져오기가 자기 솔리드를 읽는지 확인합니다. 가져오기 번호에 있는 같은 솔리드는 크기가 바뀌어도
유지합니다. 새 파일이 솔리드 번호를 다르게 매기면(예: 같은 부품을 다시 쓴 파일) 같은 이력 항목에서 가져오기를 제품
이름과 배치가 같은 새 파일의 솔리드로, 여럿이면 부피와 중심이 이전 솔리드와 맞는 것으로 다시 연결하고, 가져오기마다
이제 읽는 번호를 알려 줍니다. 다시 연결된 가져오기는 면 번호가 새로 매겨지므로 그 조건은 면을 다시 고르도록 적고, 그
모서리의 필렛이나 모따기는 교체를 거부합니다. 이렇게 가려낼 수 없는 파일은 새 파일에서 이름이 같은 솔리드를 적은 말로
거부하고 아무것도 바꾸지 않습니다. 단계마다 표시를 그 이력 항목에 두므로
실행 취소와 다시 실행이 문서와 함께 표시를 되돌립니다. 한계: 표시는 문서에 저장되지 않으므로 다시 열면 확인하지
않은 바뀜 행과 삭제된 `separated` 항목을 다시 표시할 수 없습니다. 브라우저 점검은 저장 전 확인(기본 대화상자)을 실행해 보지 않으며, 이 단계들은 Linux에서만 실행했고 macOS와
Windows에서는 실행하지 않았습니다.

**결과 이름.** 실행은 버전 13의 결과 이름(`cad-steady-heat-v4`, `cad-transient-heat-v2`, `cad-electric-v2`,
`cad-joule-v2`, `cad-structural-v2`, `cad-sweep-v2`)으로 저장합니다. 이전 이름으로 저장한 실행도 모양이 같아
전과 같이 열고 보여 주고 내보내며, 이전 이름의 실행은 같은 해석 종류의 새 실행과 비교됩니다.

**거부와 안내.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다.

- **배치.** 완전히 배치되지 않은 조립체는 남은 자유도와, 아직 움직일 수 있는 인스턴스마다 남은 움직임(축 방향 이동,
  mm 단위의 점을 지나는 축 둘레 회전)을 알려 주고, 충돌하거나 중복된 구속을 이름합니다. 저장된 배치가 구속을 더 이상
  만족하지 않으면 mm와 도 단위의 어긋남을, 맞댄 면이 닿아 있지 않으면 그 면을 알려 줍니다.
- **면과 한도.** 구속에 맞지 않는 곡면의 면(맞댐에는 평면, 동심에는 원기둥면이나 원뿔면이 필요)은 그 면과 곡면을
  이름합니다. 인스턴스, 부품 정의, 바디가 너무 많으면 개수와 한도를 알려 줍니다.
- **인스턴스.** 두 인스턴스의 바디가 겹치면 떼어 놓을 인스턴스를 이름하고, 아주 조금 파고든 바디는 커널이 접촉으로
  메시를 만들 수 없는 것으로 알려 줍니다. 무언가 쓰고 있는 부품 정의나 인스턴스를 지우려 하면 그것을 쓰는 항목을
  이름합니다.
- **STEP.** 이 버전에서는 조립체를 STEP으로 내보내지 않습니다. 파일 › STEP 내보내기는 요청 전에 거부하고, 각 부품을
  자기 부품 문서에서 내보내라고 알려 줍니다.
- **안내.** 조립체 편집 뒤에 Studio는 해당하는 것만 알려 줍니다: 부품 편집이 바꾼 인스턴스, 없어진 바디·접촉 설정,
  확인할 면, 새로 생긴 접촉(접합)과 더 이상 닿지 않는 접촉.
- **결과.** 조립체의 실행도 부품 문서의 실행처럼 읽고, 보이고, 저장하고, 열고, 브라우저 복구에서 되살립니다: 정상
  열전도, 과도 열전도, 전기, 줄 발열, 두 요소 차수의 구조와 열-구조, 훑기. Studio 판독기는 기록의 `instances`(조립체에만,
  `document` 바로 뒤, 문서의 것과 같음), 인스턴스로 이름한 면과 접촉(`inst4:body3/extrude2/…`,
  `~inst4:body3|inst5:body3`), 부품 항목과 인스턴스 자기 항목에서 정해지는 인스턴스 바디의 재료를 받습니다([버전 13
  10절](cad_document_v13.md#10-스터디-실행-결과)). `instances`가 없거나 자리가 다르거나 문서의 것과 다른 기록, 그리고 이 키가
  있는 부품 문서의 기록은 거부합니다. 전에는 Studio가 조립체의 기록을 모두 거부해("Invalid heat result.") 조립체의
  결과를 볼 수 없었습니다.

### 매개변수 훑기, 비교, 내보내기(버전 12)

상태: Studio에 들어 있음(6c단계). [버전 12 계약](cad_document_v12.md)은 훑기(모델의 매개변수 하나를 2~16개 값으로
바꾸며 스터디 하나를 실행), 두 실행의 비교, 메시와 결과의 내보내기, 실행 전에 알 수 있는 크기 한도를 더합니다.

**훑기.** 버전 12 모델에서는 *스터디 추가*에 *매개변수 훑기*도 있습니다. 새 훑기는 모델의 첫 스터디(없으면 정상 열)를
모델의 첫 길이의 절반, 그대로, 두 배 값으로 실행합니다. 훑기를 골라 실행할 스터디, 매개변수(스케치 치수, 형상의 수치
값, 재료 속성, 메시 크기를 뺀 조건 값, 바디 열원 중 하나이며 현재 값과 단위를 함께 보임), 값을 정합니다. 값은 쉼표로
나눠 입력하거나 처음·끝 값과 개수로 *등간격*이나 *로그 간격*을 눌러 유효숫자 6자리로 씁니다. Studio는 입력한 값을
커지는 순서로 정렬하고 그렇게 했다고 알리며, 겹친 값이나 2개 미만·16개 초과는 편집 전에 거부합니다. 목록에는 훑기마다
이름, 스터디, 매개변수, 값이 나옵니다.

**훑기 실행.** *스터디 실행*은 훑기도 다른 스터디처럼 작업으로 실행합니다. 그 아래 줄은 실행 중인 점의 단계 앞에
*n개 점 중 k번째*를 보여 주고, *실행 취소*는 훑기를 끝내되 끝난 점은 남깁니다. 버전 12 모델에서 *크기 추정*은 메시를
만들기 전에 서버에 고른 스터디를 보이는 메시 설정으로 실행할 때의 사면체·절점 수, 메모리, 시간과 서버 한도를
묻습니다(훑기는 가장 큰 점과 모든 점의 시간). 실행이 메시 전에 거부될 것이면 그 거부를 보여 줍니다. 이 수치는 위쪽 값이고
그렇게 적습니다(*많아야 …*). 실행이 늦게 거부되지 않도록 서버가 메시 전에 예상 사면체의 1.86배를 잡으므로 실제 실행은 대개
더 적게 듭니다(NIST CTC-01, 40 mm에서 사면체는 약 절반). 한 메시에서 한 번 푸는 스터디의 시간과 그 1차 구조의 메모리는 센 수의
1.2배로 잡습니다. 그 줄은 셈과 배수를 밝힙니다: *메시 전에 센 사면체 약 N개에 안전 배수를 곱한 수치입니다: 사면체와 절점에는 1.86,
시간에는 1.2, 메모리에는 1.2.* **사면체 메시 생성**으로 이 설정의 메시를 만들었으면, 추정은 그 메시의 사면체와 절점 수도
보이며 실행도 같은 방식으로 메시를 만듭니다. 그 위의 수치와 그에 따른 거부는 추정에서 나온 것입니다
([버전 16 21.2절](cad_document_v16.md#212-메시-전의-셈)). 2차 스터디에 붙는 2차 미지수는 위쪽 값이 아니어서
*약*으로 둡니다.

**두 배 크기와 비교**(한 곳에만 있음: 스터디의 추정이 보이면 그 *해석 실행* 옆에서 그 스터디에 대해, 아니면 정상 열의 추정 옆)는 같은 것을 실행 크기와 그 두 배에서 한 번의 요청으로 묻습니다. CAD 작업기가 두 크기를 위해 모델을 한 번만
읽으므로 두 추정이 추정 하나만큼 걸리며(NIST FTC-11에서 약 7초, 따로 물으면 약 11초), 요청은 상태 표시줄에 멈춤과 함께
보입니다. 크기마다 한 줄씩 나옵니다. 큰 크기의 사면체가 작은 크기의 90 %보다 적으면 얼마나 적은지 알리고 그 크기를
**쓰기**(메시 크기를 채움)로 제안합니다. 그렇지 않으면 여기서는 휘어진 면이 메시를 정하므로 크기를 키워도 거의 줄지 않는다고
알립니다(NIST FTC-11에서는 4 mm의 추정이 2 mm보다 크고, 실제 메시의 수는 거의 같습니다). 추정이 움직이는 방향만으로 크기를
제안하지 않습니다. 실행이 거부할 크기는 그 이유와 함께 이름을 알리며, 그때는 크기를 비교하지 않습니다.

**훑기 결과.** *결과*의 *스터디 실행*에 훑기 실행도 함께 나옵니다. 끝난 점, 거부된 점, 취소된 점의 수를 알리고,
점들이 가진 이름 중 고른 요약 값 하나(단위와 함께)를 매개변수에 대해 그리며 거부된 점에서는 선을 끊고, 점마다 값,
상태, 고른 값이나 그 점의 모델로 쓴 거부 문장, 메시 크기를 보여 줍니다. *이 점 실행*은 그 점의 모델로 훑기의
스터디를 보통 실행으로 돌리며, 그 실행은 장과 함께 결과에 나옵니다(정상 열 훑기에는 없음). *표 내려받기 (CSV)*는
훑기의 표를 `<모델 이름>-<훑기 ID>.csv`로 저장합니다. 말이 있는 요약 이름(모드 실행의 *모드 1의 진동수*와
*푸는 바디의 질량*, 납작한 요소를 뺀 최대 폰 미제스)은 선택, 그래프 제목, 표의 열에서 페이지 언어의 그 말로 보이고,
포인터를 올리면 키가 보입니다. 말이 없는 이름은 키로 보이며, CSV는 키를 그대로 둡니다.
3D 모델의 세션은 다른 실행과 함께 훑기 실행도 담고, 쓰고 다시 읽으면 문서와 모든 기록이 그대로 돌아옵니다.

**두 실행 비교.** 버전 12 모델에서 *결과*의 스터디 실행마다(훑기 제외) 같은 종류 스터디의 이전 실행과 *비교할 실행…*을
고를 수 있습니다. 표는 두 실행의 요약 값을 단위와 함께, 차이(이 실행 − 다른 실행)와 함께 보여 줍니다. 두 실행이 같은
메시에서 장 지도를 담고 있으면 온도, 전위, 폰 미제스 응력의 차이 지도를 0을 중심으로 대칭인 범위로 표면에 그리고(이
실행이 높은 곳이 빨강) 결과 머리줄(*결과 2 − 결과 1 · 온도*) 아래 그래픽 보기에 그리며, 메시가 다르거나 지도가 없으면 Studio가 그 이유를 알리고 표만 보여 줍니다.

**내보내기.** 버전 12 모델에서 *결과*의 스터디 실행마다(그리고 현재 정상 열해석 실행) 지도 위에 *내보내기* 버튼 줄이 있어
`<모델 이름>-<스터디 ID 또는 steady>.<확장자>` 이름의 파일을 내려받습니다: 브라우저가 실행에서 바로 쓰는 요약 CSV와
과도 열 부분의 시간 변화 CSV, 그리고 서버가 쓰는 Gmsh MSH 4.1 메시와 VTU 결과(저장 시각마다 지도를 담은 실행은 저장 시각마다 VTU와
`fields.pvd`를 담은 ZIP, 지도를 하나만 담는 결합 없는 열-구조 실행은 VTU 하나, 지도를 담은 실행만), 재현 꾸러미(문서, 실행, 목록을 담은 ZIP). 선택 구성 `simcase[export]`가 없는 서버, 지도가
없는 실행, MSH 형식이 받지 않는 이름은 문장으로 알려 줍니다.
측정한 비용을 담은 실행은 걸린 시간과, 서버가 잴 수 있었다면 최대 메모리를 보여 줍니다. 이것은 실행의 뜻에 들지 않아
현재·이전 결과의 판단은 그대로입니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다.

- **비교.** 같은 종류 스터디의 실행이 아니면 비교할 수 없고, 메시가 다르거나 장 지도가 없는 실행은 요약만
  비교하며 Studio가 그 이유를 알려 줍니다.
- **내보내기.** 서버에 선택 구성 `simcase[export]`가 없는 결과 파일, 장 지도가 없는 실행, MSH 형식이 받지 않는
  면·바디 이름을 각각 알려 줍니다.
- **메모리.** 메시 전 추정이나 메시로 계산한 메모리가 서버의 실행 하나 한도를 넘으면 추정값과 한도를 MB로
  알려 줍니다.
- **훑기.** 훑기가 바꾸거나 실행하는 것(치수, 형상, 재료, 조건, 바디 설정, 스터디)을 지우려 하면 그 훑기를
  이름하고, 훑기의 없는 스터디나 매개변수, 다른 훑기를 실행하려는 훑기, 서로 다르고 커지는 2~16개의 수가 아닌
  값 목록, 쓰일 칸의 범위를 벗어난 값은 훑기에서 값의 순서와 함께 알려 줍니다.

### 선형 구조와 열-구조 연성(버전 11)

상태: Studio에 들어 있음(6b단계). [버전 11 계약](cad_document_v11.md)은 재료의 탄성 속성, 면의 구조 조건(지지와
하중), 그리고 두 스터디 종류를 더합니다: 정적 선형 탄성, 그리고 열해석의 온도가 하중이 되는 같은 해석(열응력).

**재료와 구조 조건.** 버전 11 모델에서 재료 행마다 영률(Pa), 푸아송 비, 열팽창 계수(1/K)를 더 받습니다. 버전 10
속성처럼 선택이며 함께 적용하면 실행 취소 한 단계입니다. 버전 17 모델에는 선택 사항인 **항복 강도**(Pa)가 더해지며, 이것은
좌굴 스터디만 읽습니다. 첫 좌굴 하중에서 각 바디의 응력을 그 바디 재료의 항복 강도와 비교합니다. 좌굴 스터디에 필요한 빈
칸(영률, 푸아송 비)은 고유 진동수 스터디처럼 그 스터디에 *필요*하다고 보입니다. 고른 면의 조건에 구조 종류가 더해집니다: 고정 지지, 변위
지정, 대칭, 압력(Pa, 입체로 누르는 쪽이 양수), 전체 힘(N, 면에 고르게 나뉨). 변위 지정은 x, y, z 성분을 모델 단위로
받으며 비운 성분은 자유이고, 세 성분이 모두 0이면 Studio가 고정 지지를 대신 권합니다. 한 면은 열·전기·메시 크기
조건과 함께 구조 조건 하나를 가질 수 있고 따로 빼기가 있습니다. 덮인 면은 열 종류처럼 구조 종류도 거부합니다. 구조
조건의 값은 성분(`x 0.25 mm, z −1 mm`), 압력, 힘 벡터로 읽힙니다.

**구조 스터디.** 버전 11 모델에서는 *구조*와 *열-구조* 스터디도 고를 수 있습니다. 열-구조 스터디는 무응력 온도(K,
새 스터디는 293.15 K)와 하중이 되는 온도를 받습니다: 열 조건의 정상 열, 또는 모델의 과도 열·줄 발열 스터디의 끝 시각
온도. 목록에서는 예를 들어 *Hot wall · 열-구조 · 무응력 293.15 K, 하중: 정상 열*로 읽힙니다. 종류를 바꾸면 시간 격자처럼
두 값을 세션 동안 보관합니다. 맞닿은 바디를 분리로 두면, 구조 스터디는 실행 전에 그 바디들이 힘을 전하지 않아
하중을 받으면 서로 파고들 수 있다고 알려 주며, 결과가 그 깊이를 알려 줍니다. 실행 중인 구조 스터디는 메시(열-구조는
열해석도) 다음에 *구조 푸는 중*을 보여 줍니다.

**구조 결과.** *결과*의 *스터디 실행*에 구조 실행도 함께 나옵니다. 지지 조건마다 반력(지지 조건이 입체에 주는 힘,
벡터와 크기. 지지와 하중은 *고정 지지 (bc9)*처럼 종류와 ID로 부름), 하중마다 가한 힘, 그 힘들(열-구조 실행은 열 하중도)의 크기에 대한 힘 평형, 더 큰 일에 대한 하중이 한
일과 응력의 일 사이 차이(둘 중 하나라도 10⁻⁹를 넘으면 해석이 거부함), 그리고 바디마다 최대 변위, 최대 폰 미제스 응력, 주응력 범위, 구조 스터디라면 변형
에너지를 보여 줍니다. 열-구조 실행은 먼저 어떤 온도가 하중인지(정상 열, 또는 열 스터디의 끝 시각) 알려 줍니다. 분리된
바디가 맞닿아 있으면, 이 버전은 그 사이에 힘을 전하지 않으므로 하중에서 서로 겹치는지와 얼마나 겹치는지 알려 줍니다.
지도는 변형된 형상 위의 폰 미제스 응력으로 시작하고, 최대·최소 주응력은 한 색 범위를 함께 쓰며, 변위와 열-구조 실행의
하중 온도도 지도로 볼 수 있습니다. 변형 배율은 자동(가장 큰 변위를 모델 대각선의 5 %로)이고, 직접 입력할 수 있으며(1은
실제 크기), 모델과 함께 저장하지 않습니다.
**보이는 바디**는 정상 열해석 온도장처럼 모든 스터디 지도에서 쓸 수 있습니다. 구조·열-구조 지도, 저장 시각마다의 과도 열
지도, 전기와 줄 발열 실행의 온도와 전위 지도입니다. 바디를 빼면(예: 부품을 둘러싼 공기 영역) 남은 바디의 경계를 실행이
보관한 장에서 만들어 그립니다. 1차에서 그곳의 응력은 그 바디들의 사면체만으로 낸 부피 가중 평균입니다. 실행의 표면이 모든
사면체에 쓰는 규칙과 같으므로, 무른 바디가 부품 면의 응력을 끌어내리지 않습니다. 절점에서 읽은 실행은 각 꼭짓점에서 그
바디의 절점 응력 행을 쓰므로 바디를 감춰도 다른 바디의 색이 바뀌지 않으며, 막대는 보이는 바디의 절점 값에서 끝납니다. 모든 바디를 보이면 실행의 표면 그대로이고, 바디가
하나인 실행에서 그 바디로 만든 표면은 값마다 실행의 표면과 같습니다. 일부만 보인 지도는 그 표면의 범위로 칠하고, 범례가 실행
전체의 범위를 함께 적습니다. 바디를 모두 빼면 하나 이상 고르라고 알립니다. 절연 바디의 마디에는 전위가 없어 회색으로
그립니다.
3D 모델의 세션은 스터디·정상 열해석 실행과 함께 구조 실행도 담고, 쓰고 다시 읽으면 문서와 모든 기록이 그대로
돌아옵니다.

**거부.** Studio는 새 거부마다 코드와 매개변수로 영어·한국어 문장을 만듭니다.

- **지지.** 드러난 면에 지지 조건이 없는 바디 묶음은 이름을 밝히고 고정 지지, 변위 지정, 대칭면 중 하나를 더하라고
  알려 줍니다. 분리된 바디는 각자 지지 조건이 필요하지만, 접촉한 바디(버전 17)는 하나가
  지지되면 접촉으로 서로를 받칠 수 있습니다. 지지 조건이 강체 운동을 다 막지 못하면 남은
  움직임을 하나씩 보여 줍니다: 축 방향 이동, 축 둘레 회전(실행이 주면 지나는 점을 mm로), 또는 회전과 이동이 섞인
  움직임.
- **대칭면.** 평평하지 않거나 x, y, z축에 수직이 아닌 대칭면은 이유와 함께 이름을 밝히고, 뒤의 경우에는 고정 지지나
  변위 지정을 권합니다.
- **만나는 지지.** 모서리나 점에서 만나 같은 변위 성분을 다른 값으로 붙잡는 지지 조건은 그 면을 이름합니다.
- **재료, 스터디, 범위.** 영률, 푸아송 비, 열팽창 계수가 없으면 바디, 재료, 속성을 이름합니다. 열-구조 스터디가 쓰는
  열 스터디를 지우려 하면 그 스터디들을 이름하고, 없는 열 스터디나 과도 열·줄 발열이 아닌 열 스터디는 해당 스터디에서
  알려 줍니다. 성분이 하나도 없는 변위 지정과 범위를 벗어난 새 값은 그 칸이 받는 값을 알려 줍니다.
- **평형.** 힘 평형이나 일 검사를 통과하지 못한 구조 해는 오차를 알려 줍니다.

### CAD 돌출 바디의 정상 열해석

면에 고정 온도를 지정하고 **열전도율**을 W/(m·K)로 입력한 뒤 **정상 열해석 실행**을 누릅니다. 솔버는 **체적 메시**에 입력한 목표 크기로 사면체를 만들고 CAD 면 이름으로 경계조건을 적용합니다. 열전도율은 바디 전체에서 일정하고 바디 전체에 **체적 발열률**(W/m³, 기본값 0)을 지정할 수 있으며 온도를 지정하지 않은 면은 단열입니다. 결과에는 바디를 둘러싼 상자의 중앙 좌표와 그 점에서 보간한 온도, 고정 온도 면별 열전달률이 표시됩니다. 중앙이 바디 밖이면 온도 대신 그 사실을 표시합니다. 양수 W는 바디에서 밖으로 나가는 열을 뜻합니다. **온도장 보기**는 해당 결과의 형상 위에 온도 분포를 표시합니다.

20×10 mm 평판의 돌출 시작면을 300 K, 끝면을 320 K, 열전도율을 10 W/(m·K)로 지정합니다. 깊이 5 mm에서 한 번 실행하고 깊이를 8 mm로 바꿔 다시 실행합니다. 두 결과의 중앙 온도는 모두 310 K이며, 시작면 열전달률은 각각 +8 W와 +5 W, 끝면은 −8 W와 −5 W입니다. 두 번째 실행 뒤 **파일 → 다른 이름으로 저장**을 선택합니다. 새 탭에서 파일을 열면 현재 CAD 모델과 두 결과가 함께 복원됩니다. 각 결과의 **저장 입력으로 재계산**은 그 결과의 형상·온도·열전도율·메시 크기로 다시 풀어 결과 한 건을 갱신합니다. 5 mm 결과를 재계산해도 현재 모델의 깊이는 8 mm로 유지됩니다. 그 목록에 있는 스터디 실행은 스터디에서 다시 실행하며, 그 **저장 입력으로 재계산**은 꺼져 있습니다.

내부 발열을 시험하려면 두께 5 mm와 위 온도·열전도율을 유지하고 체적 발열률을 8,000,000 W/m³로 입력하세요. 이론상 중앙 온도는 312.5 K입니다. 차가운 면에서 12 W가 나가고 뜨거운 면에서 4 W가 들어와, 순유출 8 W와 내부에서 발생한 열이 일치합니다. 목표 요소 크기를 3, 1.5, 0.75 mm로 줄이며 저장된 온도장을 비교할 수 있습니다. 한 점의 온도 오차는 중간 메시에서 커질 수도 있습니다. 고정온도 면의 열반력으로 계산한 열전달률은 거친 메시에서도 열수지를 만족할 수 있습니다.

열해석 이력이 있는 CAD 세션은 버전 2로 저장합니다. 발열이 0인 결과는 기존 `cad-steady-heat-v1` 형식을 사용합니다. 발열이 있는 결과에는 `cad-steady-heat-v2`로 체적 발열률과 총 발열량(W)을 함께 기록합니다. 각 결과는 작도 명령과 지정 온도, 해석 설정, 메시 키, 중앙 온도, 부호 있는 면별 열전달률, 솔버 버전을 담습니다. 전체 결과에는 체적 메시와 절점별 온도(K, float64), 화면용 온도장도 있습니다. 세션은 16 MiB, 이력은 10건까지입니다. 용량을 맞추기 위해 온도장을 제외하고 저장하는 옵션을 선택하면 입력과 수치 결과를 보존하며 나중에 재계산할 수 있습니다. `POST /api/model3d/cad/heat`의 입력은 `doc`, `h_mm`, `conductivity`이며, 선택 항목 `heat_source_density`에는 0 이상의 W/m³ 값을 넣습니다.

## 3D 모델(실험적)

고른 면에서 저장한 프로젝트까지 두 3D 카드를 단계별로 따라가려면
[3D 튜토리얼](studio_3d_tutorial.md)을 보십시오.

상태: **실험적.** Library의 **3D models (experimental)** 묶음에 카드 **Via in a layer stack (3D heat)**
(`layer-stack-3d`)가 응용 카드들 옆에, 그 사이가 아니라 따로 있습니다. µm 단위, 200 × 200 µm 영역(z는 0부터 `500 + t_ox + 100`, 곧 610 µm까지라
위끝이 층을 따르고 `t_ox`가 바뀌어도 `z1`이 맨 위 면으로 남음)의 3d
구성 요소이며, `layers` 특징 `stack` 하나(기판 Si 500 µm, k = 130 W/(m K); 산화막 SiO2 10 µm, k = 1.4 W/(m K); 위 실리콘
`Si (top)` 100 µm, k = 130 W/(m K))와 산화막을 지나는 나중의 상자 `via`(x와 y는 [90, 110] µm, z는 [500, 510] µm, Cu, k = 400 W/(m K))로 되어
있습니다. 형상은 설계의 매개변수 둘을 담습니다: `t_ox` = 10 µm은 산화막
두께이자 via의 높이(z는 500부터 `500 + t_ox`까지), `via_w` = 20 µm은 via의 너비(x와 y는 `100 - via_w / 2`부터 `100 + via_w / 2`까지)이므로
via는 언제나 산화막만 지납니다. 산화막 두께 칸은 *= t_ox (10 µm)*로 읽히고, via 행은 서버 검사가 계산한 크기인
*20 × 20 × 10 µm*를 그대로 보입니다. 여기서 via는 정사각형입니다: *Square via: a box through the oxide, in a layer stack · Preset: heat source 1e12 W/m³ in Si (top) (4 W)*
(서버 검사가 Si (top)을 4,000,000 µm³로 주므로 4 W). 위 실리콘은 `Si`와 같은 물성의 제 재료 `Si (top)`을 갖는데, 이는 오늘 열원이 영역을 재료
이름으로만 가리키기 때문입니다(`stack.top` 같은 층이나 특징 이름은 열 종류의 영역이 아님). 물리는 Heat transfer (3D)입니다:
`z0`에 300 K, `Si (top)`에 열원 1e12 W/m³(모두 4 W), 나머지 바깥 면은 모두 단열. 열원은 시험 값이며(카드를
약 1178 K까지 데움), 2 mW 열점 변형은 나중 카드입니다. 카드를 고르면 3D 모델이 탭에 더해지고, 작업 공간 모델과 다중물리 모델은 그대로이며, 다른 모델의 카드는
그 모델로 돌아갑니다. 3D 모델은 **Mesh 1**로 메시하고 **Run**으로 풉니다(아래). 세션 파일에서 연 3D 모델의
제목은 그 카드의 제목, 없으면 문서의 `name`, 그것도 없으면 파일 이름입니다.

meshloom을 거쳐 메시하는 3D 모델(extrude를 뺀 모든 경로: 층 구조 카드의 각기둥, 비아 카드의 빌더 원기둥, 상자와 일반 형상)은
meshloom이 없는 서버에서 메시할 수 없습니다. meshloom은 simcase의 의존성이 아닙니다. 그러면 모델의 검사가 **Run** 전에 엔진의
말(실행과 `simcase validate`의 말, 평범한 상자에는 그 조언까지)로 알리고, 메시지가 *설치한 뒤 Studio를 다시 시작하세요.*를
덧붙입니다. 보기는 그대로입니다. `layers` 특징 하나뿐인 모델은 extrude 경로라 meshloom 없이 실행되므로 검사를 통과합니다.
컴파일된 커널 없이 설치된 meshloom도 Studio의 말로 같은 식으로 알립니다.

묶음의 두 번째 카드 **Copper via through a slab (3D heat)**(`via-slab-3d`)는 m 단위, 2 × 2 m 영역(z는 0–1 m)의 3d 구성
요소로, 배경은 `slab`(k = 1 W/(m K))이고 원기둥 `via` 하나(x–y 중심에서 r = 0.3 m, 슬래브 전체를 지남, `copper`, k = 100
W/(m K))가 있습니다: meshloom의 `via_in_slab` builder 형상([builder 형상](geometry_engine3d.md#builder-모양의-원통과-구슬라이스-3)).
물리는 `z0`에 300 K, `z1`에 301 K, 나머지 바깥 면은 모두 단열입니다. 트리는 *1 Cylinder via* · *r 0.3 m · z 0–1 m*와
*Form result* · *2 regions · 9 faces*로 읽히고, 보기는 형상을 표시용으로 그립니다(`via.side` 같은 곡면의 이름에 *Shape drawn for display; the mesh
follows it to within its size*가 붙음). Mesh 1과 Run은 카드 1처럼 받습니다. 실행의 값에는 실행 자신의 *Heat rate through z0* 옆에
*Expected heat rate 31.99 W (parallel formula)*가 보입니다: Q = ΔT/L · (k_v·πr² + k_s·(A − πr²)), 실행의 문서에서 계산(A와 L은
영역의 면적과 높이, r은 원기둥의 반지름, k_v와 k_s는 구리와 슬래브의 열전도도, ΔT는 `z0`과 `z1`의 고정 온도에서). 식이 맞는
경우(슬래브 높이 전체를 지나는 원기둥 하나, 정확히 `z0`과 `z1`의 고정 온도, 열원 없음, 모든 값이 수나 물리량)에만 보이고, 아니면
줄이 없습니다. 실행의 31.75 W가 그보다 작은 것은 그려지고 메시된 원기둥이 내접 다각형이기 때문입니다. 프로젝트는 3D 모델 하나를 담습니다: 카드 1의 모델을 담고
있는 동안 Library의 카드 2는 **Open model**로 읽히고(반대도 같음), 누르면 먼저 묻습니다: *Open Copper via through a slab (3D heat)?*는
담긴 모델(*This project holds Via in a layer stack (3D heat); a project holds one 3D model.*)과 Studio가 가진 상태에서 무엇이
빠지는지 밝힙니다: *Replacing drops Via in a layer stack (3D heat) from this project: its
document and its 1 run.*, 그다음 *It is not saved to any file, so all of it is lost unless you save first.*(또는 *It has changes
since the last File › Save to study.json; …*, *It is saved in study.json with no changes since.*, 또는 16 MiB를 넘어 맵 일부를 빼고
저장한 뒤에는 *It is saved in study.json without the surface maps of Run 1; if you replace this model, reopening that file gives
Run 1 with values only, and Recompute brings its map back.*), *Browser recovery keeps its last copy; Library › Continue where you left off brings it back.*,
 다른 모델은 그대로라는 것. **Save and replace**(File › Save 뒤, 파일에 3D 모델이 저장된 것으로 읽힐 때만
바꿈; 16 MiB를 넘으면 크기 질문의 답을 기다리며, 맵 없이 담은 실행을 밝히는 Keep의 파일은 저장된 것으로 칩니다; 저장이 Cancel을 포함해
아무것도 쓰지 않고 끝나면 *Not replaced: the project file was not saved.*), **Replace without saving**, **Open in a new tab**, **Cancel**을
둡니다. Open in a new tab은 `/workspace?card=via-slab-3d&fresh=1`을 엽니다: 그 카드로 자기 프로젝트를 시작하는 새 탭입니다. 그 탭에는 아무것도
복구되지 않습니다: 브라우저 복구를 제안하지도 쓰지도 않으며(*This tab was opened for one 3D model: it offers no
browser recovery and keeps none.*), 그래서 그 탭을 연 탭의 복구는 그대로입니다. Replace 뒤 프로젝트는 더 이상 원래 파일이 아닙니다: 저장할 때까지 머리글은 새 모델 이름으로 *Copper via through a slab (3D heat) · not saved to a file · …*로 읽힙니다. Replace 뒤 Messages의
**Undo**는 이전 이름과 프로젝트 파일과 함께 이전 3D 모델을 실행 기록과 함께 한 단계로 되돌립니다(단면이나 탐침은 실행을 다시 계산). 프로젝트의 다른 모델, 그
실행, 브라우저 복구 기록은 건드리지 않습니다. 프로젝트 파일은 카드
(`layer-stack-3d` 또는 `via-slab-3d`)를 밝히고, Export › Model with runs는 카드의 파일 이름(`copper-via-through-a-slab-3d.json`)을
제안합니다.

**트리**(설계 §5.2, 이 단계 범위). 각 행의 접근 가능한 이름은 그 라벨뿐(*Mesh 1*)이고 메모(와 문제)는 그 설명이므로,
화면 낭독기나 `getByRole('treeitem', {name: 'Mesh 1'})`가 보이는 말로 찾습니다. **Component 1 · 3D · µm** 묶음에 **Parameters**(옆에 매개변수,
*t_ox = 10 µm · via_w = 20 µm*; 모든 설명과 이름표는 µm로 보이고 입력 칸은 쓴 그대로 *10 um*; Names 상자와 Faces 목록은
*Face 4 · z = 510 µm*, *area 400 µm²*), **Geometry 1**과 그 아래
**Domain**(축마다의 범위, *x 0–200 · y 0–200 · z 0–610 µm*; 카드 2는 *x −1–1 · y −1–1 · z 0–1 m*; 또는 *x 0–200 · y 0–200 µm,
z from the features*), 순서대로 번호 붙은 특징(나중 것이 이김: *1 Layers stack* · *sub · 0–500 µm · oxide · 500–510 µm · top · 510–610 µm (covered in part by 2 (via))*,
각 층의 z 범위는 쓴 그대로, `t_ox` 같은 매개변수면 검사가 평가한 값;
*2 Box via* · *20 × 20 × 10 µm*)과 **Form result**(*4 regions · 22 faces*, 서버 검사에서), **Materials**(*Si · Si (top) · SiO2 ·
Cu*), **Heat transfer (3D)**와 그 아래 **Thermal conductivity**(*from Materials*), **Fixed temperature N**마다(*z0 · 300 K*),
**Heat source N**마다(*Si (top) · 1e12 W/m³*), **Insulated**(*every other outer face*), **Mesh 1**(*size 40 µm · Estimate 7,900
tetrahedra · about 5 s*, 서버의 추정), **Study 1 · Steady**, 보관한 실행을 담은 **Results**가 있습니다. 덮임 말은 정확한 complex에서 옵니다: *covered in part by 2 (via)*, 또는 나중 특징이 전부 차지하면
*covered by 2 (b), 3 (c); adds no region*. Geometry 1의
**Add feature**는 **Box**, **Layers**, **Extrude**, **Cylinder**, **Sphere**를 내놓습니다. 새 압출은 영역 x와 y의
가운데 절반을 덮는 사각형이고, z는 영역의 4분의 1과 4분의 3 높이 사이입니다. 양식에는 **profile** 선택(*Rectangle*,
*Trapezoid*, *Polygon*), 단면 자신의 필드, **zmin**과 **zmax**, 재료, 선택 사항인 요소 크기가 있습니다. 사각형은
*profile x*, *y*, *w*, *h*(왼쪽 아래 모서리와 크기), 사다리꼴은 *profile cx*, *y*, *w*, *w_top*, *h*(계약의 필드. *w_top*을
비우면 문서에서 빠지고 *w*를 뜻함), 다각형은 꼭짓점 표 *vertex N x*와 *vertex N y*를 가지며 **Add vertex**와
**Remove vertex N**이 있습니다(꼭짓점 3–12개). 치수와 좌표에는 숫자, 단위가 있는 값, 매개변수, 식을 입력할 수 있습니다.
단면 종류를 바꾸면 숫자로 쓴 단면의 모서리 상자가 유지됩니다. Studio의 범위 확인은 크기와 무관합니다: *w*, *h*,
*w_top*은 0보다 크고(*Pad profile w must be greater than 0 mm.*), zmin < zmax이며, 숫자로 쓴 다각형은 두 변이 교차하거나
닿지 않아야 합니다(*Polygon edges 1 and 3 cross or touch.*). 창도 최소 크기도 없고, 압출이 영역을 벗어나는지는 엔진이
정합니다. 엔진이 압출을 영역으로 자르며, 밖에 있는 부분은 *outside the domain; adds no region*으로 읽힙니다. 행은
*2 Extrude pad* · *trapezoid 4 / 2 × 3 · z 0.5–2 mm*(아래 너비 / 위 너비 × 높이), *rectangle 3 × 2 · z 0–1 mm*,
*polygon, 5 vertices · z 0–1 mm*처럼 읽힙니다. 파일에서 연 다각형의 `edges` 이름은 읽기 전용으로 보이고 꼭짓점 수를
고정합니다. 파일에서 연 다각형에 사용할 수 있는 좌표 쌍이 없으면 Messages에 서버의 거부 사유가 표시됩니다.
단면 선택에서 Rectangle이나 Trapezoid로 바꿀 수 있습니다. 파일에서 연 원 단면은 *circle (not taken)*으로 읽기 전용이며
Messages에 엔진의 거부가 나오고, 단면을 고르면 바뀝니다. 압출의 면은 그 부분 이름을 가집니다: `pad.bottom`과 `pad.top`, 사각형과 사다리꼴의 옆면 `pad.y0`,
`pad.right`, `pad.y1`, `pad.left`, 다각형의 `pad.e1` … 또는 변 이름. 기운 옆면은 이름 패널에서 *Face 17 · sloped side*로
읽힙니다. 일반 경로의 원기둥이나 구 옆에 있는 사다리꼴·다각형 압출은 엔진의 말로, 그 압출에서 거부됩니다
([압출](geometry_engine3d.md#압출슬라이스-2)). 새 원기둥은 x–y 중심에서 영역 높이 전체를 지나며 r은 x–y 범위 중 작은 것의
4분의 1이고, 새 구는 중심에 있으며 r은 가장 작은 범위의 4분의 1입니다. 원기둥과 구는 meshloom의 builder 형상(슬래브를 지나는
원기둥 하나, 구 하나, 동심 구)에서, 그리고 상자와 층 사이에서는 일반 경로로 받으며, 모델을 받는지는 엔진의 말로 된 검사의 답입니다
([builder 형상](geometry_engine3d.md#builder-모양의-원통과-구슬라이스-3), [일반 원통과 구](geometry_engine3d.md#일반-원통과-구슬라이스-5)). 원기둥 행은 *r 0.3 m · z 0–1 m*, 구 행은
*r 0.3 m*로 읽힙니다. 영역에 대한 중심이나 반지름은 조합이라 서버만 검사하며, 그 거부는 범위 문장이 아닙니다. 영역 옆면을 가로지르거나 한 줄에서 닿는 원기둥은
옆면과 r에서 계산한 Studio의 제안으로 읽힙니다: *Cylinder via crosses the domain side x = 1 m. Keep cx < 0.7 m (cx + r < 1 m): cx = 0.6 m
leaves one element size (0.1 m) to the side; cx = 0.69 m forms. Or r < 0.2 m: r = 0.1 m leaves one element size (0.1 m) to the side; r = 0.19 m forms.*
이름 붙은 값마다 그 필드를 바꾸는 버튼(**Use cx = 0.6 m**, **Use cx = 0.69 m**, …, Undo 한 단계)이 있습니다. 각 필드의 첫 값은 공간이 있으면
원기둥과 옆면 사이에 메시 요소 크기 하나를 남깁니다. 경계는 엄격하고(엔진은 옆면에 닿는 원기둥을 거부), 안쪽만이며(영역 옆면 너머로 가면 원기둥이
모델을 떠남), 값은 서버 검사가 그 값으로 형상을 만들고 메시를 추정한 뒤에만 이름이 붙습니다(경계에서 한 칸 안쪽의 두 유효 숫자 값, 세
칸까지). 엔진의 문장(*cylinder 'via' crosses the side domain.x1 …* 또는 *… touches domain.x1 at one line …*)과 코드는 Details 아래에
있습니다. Details는 페이지 자신의 말로 된 첫 줄 *Cylinder via in Component 1 crosses the domain side x = 1 m.*로 시작하고, 코드, 경로(*geometry.components.c.features[0]*), 문장은 그 **For support** 아래에 있습니다. 특징 설정에는 **Move up**, **Move down**(트리 행에서 Alt+Up, Alt+Down도), **Duplicate**, **Delete**(*via
deleted; Undo restores it.*)가 있습니다. 특징을 지우면 그 특징을 고르는 `mesh.controls` 항목(이름이나 `{"feature": id}`;
다른 것과 함께 고르는 `{"any": [...]}` 항목은 나머지를 위해 남음)도 같은 편집에서 지우고, layers 특징 하나만 남는 구성 요소는 그 경로가 항목을 받지 않으므로 나머지도 지웁니다.
알림은 그 수와 까닭을 말하고, 실행 취소 한 번이면 특징과 항목이 모두 돌아옵니다. 특징의 이름을 바꾸면 그 항목이 새 이름을 따르며,
같은 편집에서 그 특징의 다른 이름도 리더가 면이나 영역 이름으로 읽는 자리에서 따라 바뀝니다(workspace-model3d.mjs의 목록
`NAME_PATHS`, 테스트가 `slot_table.json`과 맞춰 봄): 경계나 영역 이름을 키로 하는 물리 지도의 키(*via.z1*은 모든 물리 항목의
`prescribed_temperature`, `heat_source_density`, `supports`, `traction` 등에서 *post.z1*이 됨), 면이나 영역을 가리키는 값(도체의
`region`, 볼트의 `between`, 면이나 포트 목록), 그 특징을 나열하거나 `{"of": "via"}`인 이름 붙은 선택과 `boundary_tags`의 select.
물리 자신의 항목 이름(운동, 도체, 접촉, 볼트, 하중 경우)과 물리 자신의 낱말(`fixed`, `ground`, 링크를 잇는 스프링의 `between`)은
특징 이름이 무엇이든 그대로 둡니다. 앞부분만 같은 이름(*via_2*)과 특징과 같은 이름의 선택은 그 특징의 것이 아닙니다. 맨 이름
*via*도 그 이름이나 새 이름이 영역, 층의 영역(silicon 층 위의 layers 특징 *silicon*: *silicon*은 층의 영역을 가리킴), 선택, 태그,
다른 특징의 id이면 그것을 가리키므로 그대로 둡니다. 그렇게 남은 이름은 엔진이 거부하지만, 따라 바꾸면 가리키는 것이 달라집니다.
자기 `id`가 있는 특징은 그 아래 이름을 그대로 두고, 실행 취소 한 번이면 옛 이름이 모두 돌아옵니다. 특징 이름을 *background*,
*void*, *domain*이나 영역의 면 태그(*x0*–*z1*, *left*, *right*, *bottom*, *top*)로 바꿀 수 없고, layers 특징이 아닌 특징은
선택이나 경계 태그의 이름으로도 바꿀 수 없습니다: 엔진이 그 이름을 다른 것에 씁니다. 이름을 바꾼 특징의 영역이 다른 영역과
이름을 나눠 쓰고 있었으면(SiO2 층 옆의 상자 *SiO2*), 그 이름의 영역별 값(`heat_source_density`, `material_axes`, 초기 장,
`narrow_ducts`, `porous_regions`)을 새 이름에도 같은 값으로 주어 두 영역이 저마다 가진 값을 지키고, 알림이 그렇다고 말합니다.
영역 문자열(도체나 운동의 영역)은 둘을 함께 가리킬 수 없으므로 알림에 이름만 적습니다. 영역이 재료에서 오는 층의 재료를
바꾸었는데 다른 영역이 옛 이름을 지키고 있으면, 새 이름이 따로 있는 영역일 때 같은 방식으로 나누고, 그렇지 않으면(다른
영역의 이름이거나 void) 그 값이 층에 더는 닿지 않는다고 알립니다. 옛 재료에 속하는 값(`material_axes`,
`narrow_ducts`, `porous_regions`)은 층의 새 재료에 주지 않고, 그 값이 층에 더는 닿지 않는다고 알립니다. 층의 이름을 바꾸면 그 아래 이름도 따라 바뀝니다(물리, 선택, 경계 태그, `mesh.controls`에서
*stack.oxide.via.x0*이 *stack.ox.via.x0*이 됨). 층의 영역(자기 영역, 없으면 재료)은 층 이름이 아니므로 그대로 둡니다. 그 밖의 자리
(`results`, 목록에 없는 이름)는 쓴 대로 둡니다. 편집 뒤 아무것도 고르지 않게 될 항목은 엔진이 거부하므로
같은 편집에서 함께 지우고, 알림이 그렇다고 말합니다(*via is void now; Undo restores both. The mesh control that selected via went too:
nothing of via is left.*). 빈 공간(void)이 된 특징은 그 특징을 고르는 항목을 가져가고, `{"material": "Cu"}` 항목은 Cu의 마지막 특징이나
층과 함께(지우거나 재료를 바꾼 때; 항목은 바뀐 재료를 따르지 않음) 사라지며 Cu가 하나라도 남으면 남습니다. layers 영역을 재료
이름으로 고르는 항목(`"SiO2"`)은 그 이름의 영역이 남지 않으면(층의 재료를 바꾸거나, 층을 제거하거나, 그 layers 특징을 지운 때)
사라집니다. `{"any": [...]}` 안에서는 사라진 부분만 빠지고, 실행 취소 한 번이면 모두 돌아옵니다. layers 특징에는 **Add layer**와 **Remove layer**(층 1–32개)도 있습니다. 끌어 옮기기는
없습니다. **Form result**는 영역과 선택을 나열하고, 면은 보기 아래에 나열됩니다. 선택마다 Form result 아래에 자기 행도
있습니다(*lid* · *1 face*). 그 페이지는 항목, 그것이 가리키는 면(*1 face: face 5; lit in the view.*), **Delete**를 보여 줍니다. 선택을 지우면 그 선택을 고르는
`mesh.controls` 항목도 함께 지우고, 알림이 각 크기를 말합니다(*cu deleted, and the mesh size 4 um that selected it; Undo restores both.*).
선택 행이나 **Fixed temperature** 행을 열면 그 행의 면이 Geometry, Mesh, Result 보기에서 밝게 표시되고, 면 고르기가 끝나므로 고른
색이 다른 면에 남지 않습니다. 다른 행은 고른 면을 유지합니다: Heat transfer의 **Use picked face**가 그것을 읽습니다. 이전 형상의
Mesh 보기(*Mesh of an earlier geometry; mesh again to update it*)와 다른 형상의 실행의 Result 보기는 밝힌 면도 고른 면도 표시하지
않으며, 거기서의 클릭은 아무 면도 고르지 않습니다: 그 면은 지금 모델의 면이 아닙니다. 보관한 메시는 현재 문서의 검사가 같은 키로
메시할 때 현재의 것이고(`meshIsCurrent`), 실행은 그 형상이 모델의 것과 정규화해 같을 때 현재의 것이므로 열 편집은 그 면을 유지합니다
(`runIsCurrent`, `workspace-model3d-session.mjs`).

**칸.** 길이 칸마다 구성 요소 단위의 수, 물리량(`0.1 mm`), 매개변수 이름 또는 식(`100 - w / 2`)을 받습니다. 옆에는
수나 물리량의 SI 값(*= 0.00009 m*), 또는 적힌 값과 함께 매개변수(*= t_ox (10 µm)*)를 보이고, 식은 서버가 계산합니다. 비어 있거나 단위 없는 수를 담은
칸은 옆에 그 수의 단위인 구성 요소의 단위(*m* 또는 *µm*)를 보입니다. 물리량(*40 um*), 매개변수, 식은 자기 단위를 가지므로 보이지
않습니다. 요소 크기(Mesh 1의 것이든 특징의 것이든)에 넣은 단위 없는 수는 구성 요소의 단위와 함께 저장됩니다(*5*는 *5 um*). 입력마다
이름은 라벨 하나뿐이라(*cx*, *layer 1 thickness*, *Element size*) 화면 읽기 프로그램이나 `getByLabel('cx')`가 찾고, 옆의 단위와
아래의 메모(SI 값이나 초안의 문제)가 입력을 설명합니다.
서버 전에 Studio가 지키는 범위(쓸 수 있는 크기를 지키는 것이며 계약 규칙이 아님: 다른 값을 가진 파일에서 연 문서는 적힌
그대로 읽음). 매개변수나 식으로 쓴 영역 경계는 검사가 답한 뒤 그 계산된 `domain`에서 가져와 이 범위, Domain 행, Add feature의
기본값에 씁니다. 그 전에는 알 수 없으므로 그것이 필요한 범위는 기다립니다:

| 칸 | 허용 |
|---|---|
| name | 글자나 `_`로 시작하고 글자, 숫자, `_`; 특징 사이에서 겹치지 않음(층 이름은 그 특징 안에서) |
| material | 모델의 재료 중 하나, 또는 빈 값(void) |
| box xmin … zmax | 축마다 min < max; 영역이 수이면 영역 안 |
| layers thickness | 0보다 큼; 층 1–32개 |
| cylinder r; sphere r | 0보다 큼 |
| cylinder zmin, zmax | min < max(원기둥의 축은 z이며 *z (fixed)*로 보임) |
| element_size(선택) | 영역 대각선 / 400 ~ 영역 대각선 / 4 |
| Domain xmin … zmax | min < max |

거부한 값은 2D 빌더의 범위 문장을 쓰고(*Via x max must be between 90–200 µm.*, *Stack oxide thickness must be greater
than 0 µm.*, *Via element size must be between 1.68–168 µm.*) **Restore last valid value**가 붙은 강조된 초안으로 남습니다.
초안이 있는 동안 File › Save, Save As, Export는 꺼지고, Mesh는 초안을 이유로 밝힙니다. 특징의 조합은 서버만
검사합니다. **Parameters** 표는 매개변수마다 이름, 값, 종류(length 또는 ratio), 범위(문서가 줄 때), SI 값, 그것을 쓰는 칸의
수를 매개변수마다 두 줄(이름, 값, Delete; 그다음 나머지)로 보여 창에서 잘리지 않으며, 매개변수에 관한 거부(E-DOMAIN, E-EXPRESSION-KIND, 순환)는 그 행에 보입니다. 쓰이는 매개변수는 지우지 않으며,
거부는 쓰는 곳을 특징 순서로 밝힙니다: *t_ox is used by stack.oxide thickness.*(여럿이면 *w is used by domain xmax,
stack.oxide thickness, via xmin, via xmax.*).

**편집마다 검사합니다.** 문서 전체가 `POST /api/model3d/check`로 갑니다([3D 보기](studio_3d.md#보내는-것과-응답)).
거부는 Messages에 엔진의 말 그대로 보이고, 그 코드와 경로는 **Details** 아래에 있습니다(예: *sphere 'ball' is not taken
yet in a 3d component; boxes, slab layers and rect, trapezoid and polygon extrudes are, …* · `geometry.components.c.features[2]`의 `E-3D-COMBINATION`). Studio는
거기에 제 말을 더하지 않습니다. 트리는 거부가 가리키는 (나중) 특징을 표시하고, 보기는 만들 수 있었던 마지막 형상을 흐리게
*Last shape that could be formed*라는 이름과 함께 유지하며, Mesh는 *Fix 1 problem in Messages to mesh*라고 말합니다.

검사는 메시 추정(`simcase.estimate_mesh3d`)도 답하며, 형상은 만들어지지만 메시를 막는 거부도 답합니다: 한도를 넘는 요소 수
(`E-MESH-ESTIMATE`), 메셔 허용 오차 아래의 조각(`E-CONTRACT`), 한 좌표로 반올림되는 두 값(*west.x1 and east.x0 round to the
same coordinate 9000.000000000002 m (x = 9000000000000001 pm and 9000000000000002 pm)*). 이런 거부도 Messages에 같은 방식으로 보이고, 트리는 경로가 가리키는 특징을, 없으면
**Mesh 1**(*refused*)을 표시합니다. 형상은 만들어졌으므로 보기는 흐려지지 않으며, Mesh는 거부의 말을 이유로 꺼집니다.
한도를 넘는 추정(`E-MESH-ESTIMATE`)은 Messages에 한 번, 쉬운 말로 보입니다: *Component 1 needs about 19,215,000 tetrahedra;
the limit is 600,000. Element size 9.8 µm: under a minute (estimated about 45 s). Finest allowed: 6.36 µm, about 597,583
tetrahedra (estimated about 3 min).* 먼저 나오는 크기는 추정 시간이 45 s 이하인 가장 작은 값이고(엔진의 추정, 2 s에 추정
사면체당 0.26 ms를 더한 값이므로 약 165,000개; 잰 시간이 아님, [메시 시간](geometry_engine3d.md#메시-시간)), *finest allowed*는 같은 추정이 받는
세 유효 숫자 격자의 가장 작은 값입니다(한 크기가 둘 다이면 한 문장이 그것을 말함). 크기마다 같은 순서로 버튼(**Use 9.8 µm**, **Use 6.36 µm**)이
있어 Mesh 1의 **Element size**를 그 값으로 둡니다(Undo 한 단계). 메시지가 바뀌어도 머리글의 Mesh와 Run 버튼은 제자리에 있습니다. Studio 3D의 모든 메시 추정 시간(Messages, Mesh 1, 머리글의 *Meshing (expected about 45 s)*)과 형상 실험 페이지의 시간은 한 형식이며, 올림하므로 추정보다 작게 보이지 않습니다: 1분 미만은 초 단위(44.4 s는 *about 45 s*), 60 s부터는 분 단위(60.1 s는 *about 2 min*이므로 1분부터는 말이 추정의 두 배까지 될 수 있음)입니다. 기록된 연구의 기계에서(2026-11-29) 잰 문서의 어떤 실행도 추정을 넘지 않았고 추정은 그곳에서 잰 시간의 1.3–2.7배였으며, 이는 기계에 따라 달라집니다. 상한은 아닙니다: 개수가 낮게 잡힌 문서, 더 느린 기계, 개수가 보지 못할 만큼 얇은 특징은 더 걸릴 수 있습니다([메시 시간](geometry_engine3d.md#메시-시간)). 메시가 거부된 동안 머리글은 이전 *Ready*나 *Meshing* 줄이 아니라 *Mesh is not available: see Messages.*로 읽힙니다. 둘 다 검사가 찾으며(엔진의 `refused` 옆에
`suggested_size`와 `suggested_minute`, 각각의 `…_tetrahedra`, `…_seconds`, 그리고 `tetrahedra`, `limit`), 트리의 Mesh 1 행은
*too fine*으로 읽힙니다. **Details**는 *Mesh 1 of Component 1: its element size gives more tetrahedra than the limit, 600,000.*로
시작하고, 엔진의 문장(공식 *T = 6.3 sum(V/s^3)* 포함)과 그 키는 그 **For support** 아래에 있습니다. 첫 줄은 언제나 구성 요소를 트리처럼 부릅니다(키가 아니라 *Component 1*). Mesh와 Run은 *Fix 1 problem in Messages to mesh*(*… to run*), Mesh 1 페이지는 *Mesh is not available: see Messages.*라고
말합니다. 크기 칸의 이름은 **Element size**입니다.

**Mesh 1.** 그 페이지는 추정과 문서 mesh 블록의 `element_size`(물리량; 수만 쓰면 구성 요소 단위; 특징처럼 대각선/400 ~
대각선/4)를 보입니다. 리본 Compute의 **Run**은 머리말의 **Run**처럼 실행하거나 Messages가 그 이유를 말합니다. 리본의 **Mesh**는 메시할 수 있으면 머리말의 **Mesh**처럼 Mesh 1을 열고 메시하며, 아니면
Messages가 머리말의 이유를 말합니다(2D 모델의 리본 Mesh는 그대로). 그래픽 머리말의 **Mesh**는 Studio의 메시 작업([3D 보기의 메시 경로](studio_3d.md#보내는-것과-응답))을
별도 프로세스로 실행합니다: 단계(*Forming geometry → Meshing (expected about 5 s) → Checking the mesh → Ready*), 경과 시간,
추정의 두 배를 넘으면 *taking longer than the estimate*. 실행 중에는 버튼이 **Cancel meshing**이며, 취소는 프로세스를 끝내고
아무것도 남기지 않습니다(Messages에 *Meshing cancelled; nothing kept.*). 끝나면 Messages가 비아 메시 제어 전의 배포된 카드 1에 *Meshed Component 1 in 2.2 s: 1,551
nodes, 6,774 tetrahedra, 4 regions.*(시간은 그 작업의 것이며 2026-12-01 클라우드 컨테이너에서 2.2–2.4 s; 제어가 있으면 카드는 절점 2,068개, 사면체 9,816개로 나뉨)(보관한 메시면 *Meshed Component 1 (the kept mesh of this geometry and mesh block): …*)라고
말하고, 지난 실행의 상태 줄을 지우며, 페이지가 메시 통계를 나열하고(문서의 메시가 더는 맞지 않으면, 거절도 포함해 *Kept mesh
(before the last change)*라는 제목 아래), 보기가 **Mesh view**(영역별 색, 메시 모서리; 같은 조작과
면 고르기)로 바뀝니다. **Geometry**로 돌아갑니다. 형상과 mesh 블록이 바뀌지 않은 메시는 바로 재사용합니다. 편집한 뒤에는 메시
보기가 흐려지고 *Mesh of an earlier geometry; mesh again to update it*라는 이름이 붙습니다. 메시는 보기 상태입니다: Undo에도,
프로젝트나 세션 파일에도 없으며, 3D 모델을 떠나거나 닫으면 실행 중인 작업을 취소합니다.

**보기와 선택.** 보기는 [3D 보기](studio_3d.md)와 그 조작입니다(보기에서 화살표는 회전, Shift+화살표는 이동, +와 −는
확대·축소, F는 맞춤, 1–6은 축 방향 보기, 0은 등각). 3D 보기마다(형상, 메시, 결과, Compare) 왼쪽 아래의 x/y/z 축 표시가
카메라를 따라 돌아 +x가 어느 쪽인지 보여 줍니다. 포인터 이벤트를 받지 않고 탭 순서에도 없습니다. 마우스 휠은 3D 보기가 활성일 때(그 위를 클릭하거나 끌거나 Tab으로 들어간 뒤,
다른 곳을 누르거나 초점이 옮겨 갈 때까지)나 Ctrl 또는 Cmd를 누른 채일 때(트랙패드 오므리기)만 확대·축소하고, 그 밖에는
페이지나 패널을 스크롤합니다. 보기를 활성으로 만드는 클릭은 면 위에 떨어질 때만 그 면을 고릅니다. 빈 곳이면 고른 면을
그대로 두고, 이미 활성인 보기의 빈 곳을 클릭하면 고른 면이 지워집니다. 보기에서 고르거나 **Faces** 목록에서 고른(Tab, Enter) 면은 그
이름들을 검사의 면에서 보입니다: 먼저 *Selects only this face:* 아래 굵게 그 면만 고르는 이름(*via.z1*), 그다음 *Shared with other
faces:* 아래 다른 면도 가진 이름마다 *also selects face 3*을 붙입니다(자기 이름이 없으면 *No name selects only this face.*). 안쪽 면은 *Interior face: hide Si (top), the region above it, with Regions in the view toolbar to see it.*를 덧붙입니다(x나
y를 가로지르는 면은 +x나 +y 쪽 영역). 고른 면의 이름과 그 **Use for** 줄(**Temperature (K)**, **Apply**)은 면 이름 바로 아래, Faces 목록 위에 있어 목록을 지나 스크롤하지 않아도 보입니다. 보기 도구 막대의
**Regions**에는 영역마다 확인란이 있습니다. 해제한 영역은 형상, 메시, 결과 보기에서 숨겨지므로 안쪽 면을 고를 수 있습니다:
+z 보기에서 `via.z1`은 그 위의 영역 *Si (top)*을 숨기면 골라집니다. 그 목록은 Escape(초점은 **Regions**로 돌아감)와
바깥 클릭에 닫히고, 확인란 클릭에는 열린 채로 있습니다. 영역을 숨긴 동안 그 컨트롤은 *Regions (1 hidden)*로 읽히고 보기 위의 줄이 *Hidden: Si (top). Faces shown where it was are interior.*라고 알립니다. 엔진의 이름은 바뀌지 않습니다. **Use for → New selection**과 **Apply**는 그 면만 고르는 정렬된 이름 중 첫째로
`selections[<이름>] = {"boundary": <이름>}`을 씁니다(`POST /api/model3d/selection`). 어떤 이름 하나로도 고를 수 없는 면은
선택으로 만들지 않고 그렇게 말합니다. **Use for → Fixed temperature**는 같은 줄에 **Temperature (K)** 상자(비어 있음, *e.g. 330*)를
보이며, **Apply**는 올바른 온도를 기다리며 이유를 말하고(*Type a temperature in K to apply.* 또는 칸 자체의 이유), 서버 검사를 거친
뒤 모델 자신의 방식으로 면의 이름에 그 값을 씁니다(*Fixed temperature 330 K on z1.*, Undo 한 단계). 모델이 이미 영역 옆면 태그(`x0` … `z1`,
카드 1의 `z0`처럼)로 경계를 부르고 그 면이 다른 면에 없는 태그를 지니면 그 태그(카드 1의 윗면: `z1`; 세 면에 걸친 `x0`은 쓰지 않음),
아니면 가장 나중 특징의 단독 이름(예: `via.z1`, `stack.top.top`)입니다. 제 태그만 받는 extrude 경로에서는 그 면의
옆면(`left`, `right`, `bottom`, `top`, `z0`, `z1`; `x0` 면은 `left`)입니다: 열 종류가 거부하는 면(안쪽 면)은 쓰지 않고, Messages가 종류의 말(*Fixed
temperature needs an outer face; via.z1 is inside.*)을 보이며 문서는 그대로입니다. 쓴 고정 온도는 Settings에서 제 노드를
**Temperature**에 초점을 둔 채 열고, Messages는 나중 값을 따라갑니다(*Fixed temperature 310 K on z1.*). select 옆의
칸에는 **Selection name** 또는 **Boundary name** 이름표가 붙습니다.

**Heat transfer (3D).** 그 페이지는 문서의 `physics.heat` 블록(종류 `thermal.steady3d`, [그 종류](thermal_steady3d.md))을
편집합니다: 경계 이름에 **Add fixed temperature**(1–2000 K, `"300 K"`로 씀; **Use picked face**는 보기에서 고른 면에서 Use for 규칙으로 이름을 채우고 *Filled from the picked face 5: z1.*라고 알리며, 고른 면이 없으면 *Pick a face in the view first.*와 함께 꺼짐), 메시 영역에 **Add heat source**(−1e15 ~ 1e15
W/m³, `"1e12 W/m^3"`로 씀), 각각 제 페이지(값, **Delete**)가 있습니다. **Thermal conductivity**(*from Materials*)는 재료마다
`thermal_conductivity`(0.001–10000 W/(m K))를 편집합니다. **Insulated**(*every other outer face*)는 파생된 것이라 편집할 것이
없습니다. 거부한 값은 형상처럼 범위 문장과 함께 초안으로 남습니다. 편집마다 검사는 Run이 읽는 대로 문서를 읽기도 합니다
(`/api/model3d/check`의 `run` 부분): *Fixed temperature needs an outer face; via.z1 is inside.*(E-CONTRACT) 같은 거부는 Heat
transfer (3D)를 표시하고 Messages에 종류의 말 그대로 보입니다. 열 블록이 없는 모델은 *not set: Add a fixed temperature*를 보이고
표시는 없습니다. 형상 거부나 메시 전 거부가 Run의 이유에서 먼저이므로, reader가 같은 문서를 거부해도(예: 허용 오차 아래의
특징) 특징이나 Mesh 1만 표시하고 Heat transfer (3D)는 표시하지 않습니다.

**Selection lists.** **Fixed temperature** 페이지와 경계 선택의 페이지는 특징의 면을 **Selection**으로 나열합니다: 이름마다
그것이 가리키는 면과 **Remove**(Undo 한 단계), 그리고 보기에서 고른 면을 더하는 **Add picked face**(페이지를 연 채로 고름; Use for는
면 아래에 그대로)가 있습니다. 이름은 Use for 규칙을 따릅니다. 이미 고정 온도에 든 면은 거부되고(*Face 5 is already in Fixed
temperature 1.*), 이미 선택에 든 면도 거부됩니다(*Face 5 is already in lid.*). 한 면에는 고정 온도가 하나입니다. **Use for → Fixed
temperature**와 **Add fixed temperature**는 같은 서버 검사 편집을 거치며, 이미 고정 온도에 든 면을 덮는 키를 같은 말로 거부합니다(Fixed
temperature 2가 면 6을 가질 때 면 6의 키: *Face 6 is already in Fixed temperature 2.*). 문서에 이미 있는 키도 그렇습니다. 면은 편집한
문서에 대한 서버의 응답입니다. 안쪽 면은 먼저 검사되어 종류의 말(*Fixed
temperature needs an outer face; fixed_temperature_2 is inside.*)로 거부되고, 문서는 바뀌지 않습니다. 이름 있는 선택(`fixed_temperature_N` 포함)에서 밝히고, 세고, 나열하고, 중복을 검사하는 면은 서버 검사의 것
(`/api/model3d/check`의 `selections[].entries`)이며, 고정 온도의 면도 그렇습니다. 검사는 `boundary_keys`로
`prescribed_temperature` 키마다, 문서 순서대로, 그 키가 문서 자신의 경로에서 풀리는 표시 면을 답합니다(meshloom: 실행이 메시하는
복합체에서 엔진 자신의 선택자로; extrude: 그 경로의 태그, 옆면 `left`, `right`, `bottom`, `top`은 `x0`, `x1`, `y0`, `y1` 면,
`"on": "display"`; builder: 이름에 그 키가 든 면, 맨 id는 그 부분들, `"on": "display"`). 아니면 `refused`입니다(*Si names
regions, not faces*, *no tag of that name on the extrude route; …*). builder와 extrude 경로에서 이름 있는 선택은 `entries:
null`(*the builder route takes no selections*)을 답하고 아무 면도 가리키지 않습니다. 선택의 트리 주석과 페이지는 면 개수 대신
그 말을 보입니다. 페이지는 검사가 답하기 전에만 표시 면에서
이름을 직접 풉니다. 서버가 받는 다른 선택자(`{"of": …}`, `{"feature": …}`,
`{"provenance": …}`, 특징 id, 선택의 사슬, 중첩된 `any`)의 선택은 항목과 서버의 면을 보이며 이름별 목록은 없습니다. Add picked face는
`{"boundary": name}`과 `{"boundary": {"any": [names]}}`에만 있습니다. 영역 선택의 행은 *region*으로 읽히고, 그 페이지는 면이 아니라
셀을 가리키므로 밝힌 면이 없다고 말합니다. 3D 구성 요소는 문서에서 2D 구성 요소가 먼저 와도 검사가 가리키는 것입니다. **Use for → Fixed temperature**와 **Add picked face** 뒤에 페이지는 쓴 이름에 대한 서버의 면을 고른 면(extrude
경로에서는 그 옆면)과 비교하고, 더 많거나 다른 면을 덮을 편집은 문서를 그대로 둔 채 거부합니다(*The name x1 written for face 13
covers faces 11, 12, 13 on the server, not face 13 alone; nothing was changed.*, *Adding face 13 to Fixed temperature 2 would
also take faces 11, 12; nothing was changed.*). extrude 경로에서는 Messages가 옆면도 밝힙니다(*left covers faces 4, 5, 6 (the x0
side).*). 특징의 Selection 목록도 이름마다 같은 방식으로 풀므로, extrude 경로에서 `left`는 그 `x0` 옆면의 면을 나열합니다. 검사가 도는 동안 페이지는 개수를 보이지 않습니다. 선택
페이지는 *Checking the faces…*로 읽히고, 선택의 트리 행에는 주석이 없으며, 여러 면의 특징은 값만 보이고, 밝힌 면이 없고, Add
picked face는 *Wait for the check to answer, then add the face.*라고 알립니다. 여러 면의 특징은 트리
행이 면을 셉니다(*Fixed temperature 1 · 3 faces · 300 K*). 항목 하나인 특징은 사용자가 붙인 선택 이름을 그대로 보이고(*Fixed temperature 3 · lid · 310 K*),
생성된 이름이면 그 항목을 보입니다. 이미 한 면을 두 고정 온도에 둔 모델(이 규칙 전에 저장했거나 손으로 쓴 것)은 검사 뒤 Messages에서 그렇다고
말합니다: *Face 6 is in Fixed temperature 2 and Fixed temperature 3; a face takes one fixed temperature: remove it from one of them.* 서버를 기다리는 편집(Use for → Fixed temperature, Add fixed temperature, Add picked
face, Use for → New selection)은 그 사이에 모델이 바뀌지 않았을 때만 씁니다. 바뀌었으면 아무것도 쓰지 않습니다(*The model changed while the check ran;
nothing was added. Add the face again.*, *… nothing was written.*, 또는 *… no selection was made. Use the face again.*). 편집, Undo, Redo가 키를 바꾸면(builder 경로의 같은 값
묶음, 또는 한 면으로 돌아가기) 열린 Fixed temperature는 그 특징을 따라갑니다. Undo나 Redo가 `fixed_temperature_N` 선택을 없애면 그 선택의 열린 페이지도
그렇게 합니다(그 이름 중 하나를 가진 특징; 없어진 사용자 자신의 선택은 Form result를 엽니다). 둘 다 새 모델의 검사가 답하기를
기다립니다. Undo는 되돌린 편집의 줄을 Messages에서 뺍니다(Redo는 다시 보입니다). 문서가 특징을 담는 방식은 메시 경로에 따릅니다:
- **meshloom:** 선택은 `{"boundary": {"any": [...]}}`가 됩니다. 둘째 면의 고정 온도는 이름 있는 선택 `fixed_temperature_N`과 그 위의 키 하나를 키의 자리에 씁니다. 한 면으로 돌아가면 키는 다시 그 면의 이름이 되고 선택은 지워집니다.
  N은 그 이름을 쓰지 않으면 특징의 번호, 그렇지 않으면 쓰는 것 중 가장 큰 번호보다 하나 큰 수입니다(둘 다 특징을 만들 때). 특징을 지워도 다시 매기지 않으므로 트리의 특징 위치와 다를
  수 있습니다(그러면 결과는 둘 다 밝힙니다: *Heat rate through Fixed temperature 1 (fixed_temperature_2)*, 특징 페이지는 *Key:
  fixed_temperature_2*). 그 선택은 그 고정 온도의 것입니다. 그 자신의 페이지는 항목과 면을 *fixed_temperature_2 belongs to Fixed temperature 2; add or
  remove its faces there.* 및 **Open Fixed temperature 2**와 함께 보이고, Add picked face, Remove, Delete는 없습니다. 특징을
  지우면 함께 지워집니다. 고정 온도 키가 가리키는 선택은 이름(생성된 것이든 `lid`처럼 사용자가 붙인 것이든)과 선택자의 꼴에 상관없이 모두 그렇고, 그 선택에서
  선택 이름을 따라 닿는 모든 선택도 깊이와 상관없이 그렇습니다(*inner belongs to Fixed temperature 3 (through lid); add or remove its faces
  there.*). 그 면은 거기서 한 면에 고정 온도 하나 규칙으로 더합니다. 아직 쓰이는 선택(다른 선택이 가리키거나, heat 항목의 경계 이름 지도 `prescribed_temperature`, `inward_heat_flux`,
  `convection`의 키가 가리키는 것, 또는 구동 도파관 같은 물리 항목의 `ports`가 나열하는 것: *port_in is used by physics.guide.ports; remove that use first.*; 열원처럼 영역을 키로 하는 지도는 쓰임이 아님)은 지우지 않습니다: 그 페이지와 Form result의 Delete는 *inner is used by selection lid; remove that use first.*라고 말합니다. Fixed
  temperature 페이지의 Delete는 키와 그 선택을 지우되, 다른 것이 아직 가리키는 선택은 남깁니다.
  특징 페이지에서 그냥 이름(`{"boundary": "stack.top.domain.x1"}`)은 항목 하나인 목록으로 보이고, Add picked face는 그것을 항목
  둘인 목록으로 만듭니다. 그 밖의 꼴(`{"boundary": {"provenance": ...}}` 같은)은 서버가 푸는 면과 *fixed_temperature_2 is written
  in a form this page does not edit; it is shown as the server resolves it.*와 함께 읽기 전용으로 보입니다. Delete는 여전히 키와
  선택을 함께 지웁니다.
- **builder와 extrude:** 이 경로들은 선택을 받지 않으므로([그 종류](thermal_steady3d.md)) 특징은 면마다 같은 값의 키 하나이고,
  값과 **Delete**는 그 모두에 적용됩니다. 일반 원기둥이나 구가 있는 구성 요소는 meshloom 경로이지만 역시 선택을 받지 않으므로(검사의
  `selections_taken`이 false) 페이지는 같은 방식으로 면마다 키 하나로 편집하고, Use for → New selection과 선택의 Add picked face는 *A
  component with cylinders or spheres takes no selections yet.*라고 말합니다. extrude 경로에서 면은 그 옆면(`left`, `right`, `bottom`, `top`, `z0`, `z1`)으로
  불리며, 그 옆면의 모든 면을 담습니다.

*한계:* 형식에 특징 id가 없으므로 builder와 extrude 경로에서는 값이 같은 키들이 한 특징입니다. 따로 더한 같은 값의 고정 온도
둘은 하나로 보입니다.

경로는 검사 응답의 `route`입니다(`simcase.thermal3d_mesh_route`, 실행이 메시할 때 쓰는 함수). 메시 크기가 거부된 동안에도
답합니다. 트리의 묶음, Fixed temperature 페이지와 그 Delete, 고른 면, Selection 목록은 현재 문서의 응답이 준 경로만 씁니다.
그 응답이 없으면 경로를 모르며, 페이지는 그 까닭을 말합니다. 검사가 도는 동안 Use for → Fixed temperature, 고정 온도의 Add
picked face, Heat transfer의 Use picked face는 *Wait for the check to answer, then use the face.*로 읽히고, 응답이 형상의 거부이면
*The geometry is refused (see Messages): fix it, then use the face.*로 읽히며, 어느 쪽이든 아무것도 쓰지 않습니다. 트리는 고정 온도
키마다 쓰인 그대로 자기 Fixed temperature 행을 하나씩 보입니다. Fixed temperature 페이지는 제목, 이름, **Temperature**를 유지하며,
Temperature는 페이지가 보이는 키를 정합니다. 그 키들은 경로를 정하는 것(3D 구성 요소의 이름과 특징들의 종류, 순서대로: 단독 layers 특징
하나는 extrude 경로, 원통이나 구가 있으면 builder 경로)이 바뀌지 않은 동안에만 이 모델에 대해 검사가 답한 경로로 묶입니다. Open, New,
그것들을 바꾸는 편집 뒤나 응답이 한 번도 없었으면 칸은 열린 키만 정하고 페이지는 *Only z0 is set here; the fixed temperature's other
keys, if any, appear when the check answers.*라고 말합니다. 페이지는 면과 Delete를 막는 까닭도 말합니다: *The check is running: adding or removing faces and Delete wait for its answer.* 또는 *The geometry is
refused (see Messages): fix it, then add or remove faces or delete this fixed temperature.* 이름으로 친 키는 그대로 받습니다.

**Run.** 그래픽 머리말의 **Run**은 구성 요소를 메시하고(형상과 mesh 블록이 같으면 Mesh 1의 메시를 재사용) 정상 열 문제를 별도
프로세스로 풉니다(`POST /api/model3d/run`, [실행 경로](studio_3d.md#보내는-것과-응답)): *Meshing → Solving → Done*, 경과 시간,
그리고 메시 단계에서만 메시 추정의 두 배를 넘으면 *taking longer than the estimate*(추정은 풀이가 아니라 메시 단계를 다룹니다). 실행 중에는 버튼이 **Cancel run**입니다(*Run cancelled; nothing kept.*). **Study 1 · Steady**는 실행이 푸는 것을 한 줄로
보입니다: *Conditions: z0 at 300 K; heat source 1e12 W/m³ in Si (top); every other outer face insulated.* 고정 온도는
문서 순서대로, 열원은 밀도와 문서가 주는 영역 키로 적습니다. 이 줄은 발열량(W)을 적지 않습니다: 키가 어느 영역을 잡는지와 메시 부피는
서버가 정하며, 발열량은 서버가 메시에서 계산하는 실행의 *Total heat source*입니다. Run을 시작할 수 없을
때 옆의 이유는 이 순서입니다: 초안(*Correct the highlighted field or restore its last valid value first.*), 형상 거부(*Fix 1
problem in Messages to run*), 메시를 막는 거부, 검사의 run 거부, 진행 중인 실행(*Studio is already running one 3D heat model;
wait for it or cancel it.*), 그리고 같은 문서의 마지막 실행이 끝난 거부를 그 말 그대로(예: *Fixed temperature is missing on the
connected group of regions 'via': …*). 편집하면 마지막 것은 지워집니다. 문서가 보관한 실행의 문서와 같으면(키 순서는 무관,
같은 결과 형식 `thermal-steady3d-run-v1`) 머리말이 **Show Run 1**과 함께 *No need to run: Run 1 already has these results.*라고
말하고, Run은 다시 계산하지 않고 그 실행을 보입니다. 실행 직후부터 다음 편집 전까지는 같은 자리가 대신 *Run 1 is up to date with
these inputs.*라고 말합니다. 끝나면 Messages가 *Run 1 complete: maximum 1177.65 K in Si (top). Its
results belong to that run; editing the model does not change them.*라고 말하며, 위치는 값 표의 말을 씁니다: 두 영역이
나누는 노드의 최대는 *… K at the SiO2 / Si (top) interface.*로 읽힙니다. 도크의 Study sequence 머리말은 다중물리 모델의 말로 모델과 마지막 실행의
상태를 말합니다: 실행이 없을 때만 *Nothing is computed until you press Run*, 보관한 실행이 문서를 담으면 *Run 1 · solved from
the current model*, 그 밖에는 *Run 2 · the model changed since; press Run to update*(최신 실행)입니다.

**Results.** 트리에서 Mesh 1 다음에 **Study 1 · Steady**와 **Results**가 오고, 보관한 실행마다 **Run N · Temperature (surfaces)**
행이 있습니다(최대 10개; 가장 오래된 것이 먼저 빠짐). 실행의 페이지에는 값(영역과 위치를 가진 *Temperature, max (whole model)*,
*Temperature, min (whole model)*, 실행의 문서가 열원을 둘 때 *Heat source*(총 열원과 그 영역: *4 W in Si (top)*, 여럿이면
*N W in A, B*), 고정 온도마다 *Heat rate through*(면이 맞닿는 두 고정 온도는 공유 모서리를 나눔: [방법](thermal_steady3d.md#고정-온도-이름별-열률). 그 전에 저장된 실행은 *Heat rates: saved before heat rates split shared edges…* 행을 더하고, Compare는 새 실행과 비교할 때 그 열률 행에 알림을 붙임), *Total heat source*, 절대 열률 합에 대한 비율(해석기의 상대 보존 잔차; 큰 메시에서는 수용된 실행의 비율도 1e-10을 넘을 수 있음, 수지 합의 반올림 바닥: [정상 3D 열](../galerkin/thermal3d.md))을 가진
*Energy balance residual*), 열률의 부호 한 줄(*Heat rate: positive into the model, negative out of it (a fixed temperature that
removes heat shows a negative rate).*, galerkin의 반력 열률은 열을 넣을 때 양수), 메시, 문서가
다를 때 **Use this run's inputs**(Undo 한 단계), **Probe**(구성 요소 단위의 x, y, z; 결과의 면을 클릭해도 됨), 내보내기
**Surface (CSV)**, 보이는 단면의 **Cut (CSV)**, **Run (JSON)**(기록)이 있습니다. 실행 페이지의 **Cut (CSV)**와 도구 막대의 **Apply** 옆 것은
같은 파일을 내려받으며, 접근 가능한 이름은 *Cut (CSV) of Run 1 at z = 505 µm*와 *Cut (CSV) of the section shown*으로 서로 다릅니다. 이 Studio가 가진 실행에서 두 영역이 나누는
노드의 Tmax나 Tmin은 *336.05 K at the SiO2 / Si (top) interface, (38.5, 163, 510) µm*로 읽히고(`/api/model3d/runs/{id}/extremes`가 노드 둘레의
영역을 밝힘), 파일에서 연 실행은 다시 계산할 때까지 *in SiO2*로 읽힙니다. **Result** 보기는 실행의 면 온도를 채도 높은 한 지도로, 최소는 파랑,
청록, 초록, 호박색, 주황을 거쳐 최대는 빨강으로, *Surface temperature*라는 제목의 색 막대와 함께 보입니다(그 범위는 면의 것이라 표의 모델 전체 범위보다 좁을 수
있음). 막대의 오른쪽 끝은 *362.15 K (surface)*로 읽히고, 그 아래 한 줄이 실행 기록의 수로 이를 밝힙니다: *Colours span the surface, 300–362.15 K. Hottest point 362.299 K is inside Si (top), not on the outer surface.* 이처럼 모델 전체 Tmax가 들어 있는 영역을 말합니다. 모델 전체의 Tmax가 면의 최대(유효 숫자 6자리)와 같으면 *Colours span the surface, 300–1177.65 K.*입니다. 여기서 선택한 면은 온도 색을 그대로 두고 검정에 가까운 윤곽선으로 표시됩니다. 형상 보기와 메시 보기는 채움을 유지합니다. 도구 막대의 **Section**(x, y 또는 z = 구성 요소 단위의 위치, 단위는 상자 옆에 보임. **Apply** 옆의 **Middle of a layer…**는
layers 특징의 층마다 검사가 계산한 영역 안에 드는 z 범위를 *oxide (stack) · 500–505 µm*처럼 보이고(영역의 zmax가 550 µm이면 *top (stack) · 510–550 µm*,
영역 밖의 층은 보이지 않음), 하나를 고르면 가운데 (z0 + z1) / 2를 그 배정밀도 값 그대로
z = 502.5로 두고 적용합니다. 형상이 거부된 동안 목록은 *No layers to offer: the geometry is refused (see Messages)*로, 영역 안에 드는 층이 없으면
*No layer lies inside the domain*으로 읽힙니다. 서버가 거부한 단면은 그리지 않습니다: 보기와 상자는 그 전에 그린 단면을 그대로 두고, Messages가 서버의 말을
보입니다(*section z = 560 um is outside the domain of 'stack3d' (0 to 550 um)*). 위치는 보기 상태이며 저장되지 않음)은 형상 보기를 자르고,
결과에서는 실행 장의 정확한 단면을 그립니다(*Cut z = 505 µm: 833.653–939.105 K.*). 단면은 같은 지도로 그 자신의 범위에 걸쳐 칠하고(가운데가
밝은 지도는 흔히 범위 가운데에 몰리는 단면 온도에서 흰색처럼 보임), 면의 범례 아래에
제 범례(*Cut z = 505 µm*, 최소와 최대)와 그 아래 한 줄 *Colours use this cut's range, 342.405–350.836 K (8.43 K).*를
둡니다. 그 **Why steps show**(Details)는 *The colours stretch the cut's own range, so the mesh-scale steps of the P1 field show; they halve or better when the element size halves.*라고 말합니다. 비아 둘레 단면에 보이는 잔물결이 바로 그것입니다: 단면 값은 P1 장의 값이며(1e-13 K까지), 비아 둘레 고리에서 매끄러운
맞춤과의 차이는 40 µm에서 0.30 K(rms), 20 µm에서 0.10 K로 줄어듭니다. 두 범례는 보기 위에 있어 늘 보입니다. 색은 렌더러에 선형 빛으로 넘겨지므로
그려진 색이 지도의 색입니다(전에는 흰색 쪽으로 들떴음). **Apply** 옆의 **Cut (CSV)**는 그 단면을
*via-in-a-layer-stack-3d-heat-cut-z-505um.csv*로 저장하고(모델 이름, 평면, 위치; 열은 그대로 미터)
Messages가 *Cut (CSV) saved as …*라고 말합니다. 입력이 바뀐 결과는 흐려집니다(*Run 1:
inputs changed since this run*). 단면, 탐침, CSV는 서버의 실행이 필요합니다: 파일에서 연 실행은 기록만 있어 **Recompute**와
함께 *Recompute this run to cut, probe or export CSV.*라고 말하며, Recompute는 그 입력을 다시 실행해 같은 행에 넣습니다.

**Compare.** 3D 모델이 보일 때 **Compare** 탭은 보관한 실행 둘을 나란히 놓습니다: **Run A**와 **Run B**(처음에는 가장
새로운 둘; 실행이 하나면 *Compare needs two runs of this 3D model.*). 표는 각 실행의 값을 그 Results 페이지처럼(Tmax,
Tmin, 고정 온도마다의 열률, 전체 열원, 수지 잔차), 그리고 메시(노드, 사면체, 경로, 요소 크기)를 보이고, 수마다
옆에 **B − A**를 둡니다. Tmax, Tmin, 열률, 전체 열원은 반올림 안의 차(|B − A| ≤ 1e-12 × max(|A|, |B|))를 행의 단위로
*0*으로 보입니다. 서로 다른 메시에서 합한 두 실행의 열원이 둘 다 4 W이면(3.9999999999999982 W와 3.9999999999999973 W)
*−8.88178e-16 W*가 아니라 *4 W | 4 W | 0 W*로 읽힙니다. 수지 잔차는 B − A가 없고 제 자릿수를 지키며, 메시 개수는 정확히 다릅니다. 이 서버가 가진 실행의 Tmax와 Tmin은 실행 표와 같이 읽힙니다(*363.756 K at the SiO2 / Si (top) interface,
(38.5, 163, 510) µm*, `/api/model3d/runs/{id}/extremes`에서). 파일에서 연 실행은 *in <영역>*으로 읽힙니다: 실행 기록에는 그 영역
목록이 없습니다. 표 아래 한 줄이 열률의 부호를 읽어 줍니다: *Heat rates keep the run
table's sign: positive into the model, negative out of it. B − A is run B minus run A, so −31.7515 W through z0 means more heat
leaves through z0 in run B.*(예는 두 열률의 부호가 같고 다를 때만). 열률 행은 각 실행에서 특징의 위치와 관계없이 두 실행의 키로
맞추고 이름 붙입니다(*Heat rate through fixed_temperature_2*). 그 키가 이름 있는 선택이고 두 문서에서 정의가 다르면, 행은 A, B, B − A를
그대로 두고 *fixed_temperature_2 is defined differently in run B (see Inputs that differ)*로 읽힙니다. 다시 쓴 이름과 선택의 의도한
편집은 같아 보이므로, 페이지는 사실을 말하고 아무것도 숨기지 않습니다. 정의는 각 실행의 문서 안에서 정규화해 비교합니다: 그 문서의
선택인 이름은 그 정의로 읽고, `any` 항목의 순서는 세지 않으며, 항목 하나인 목록은 그 항목입니다. `{"of": …}` 같은 선택자는 같은
방식으로 정규화한 정의로 비교합니다. `z0` 같은 태그 키에는 이런 주석이 없습니다. **Inputs that differ**는 다른 문서 칸을 트리의 말로 나열합니다(*Fixed temperature z1: 301 K →
311 K*, *Parameter t_ox: 10 µm → 5 µm*, *Mesh element size: 0.1 m → 0.12 m*; 없으면 *Same inputs.*). 두 실행은 기록의
메시 다이제스트(`values.mesh.digest`, 서버가 메시의 노드 좌표·사면체·영역으로 만든 SHA-256)가 같으면 메시를
공유합니다. 그래서 두 실행 사이에 선택이나 경계를 더해 문서의 메시 키가 바뀌어도 메시는 같습니다. 다이제스트가 생기기 전의 Studio가
보관한 실행에는 다이제스트가 없습니다. 그런 실행은 메시 키(문서의 geometry와 mesh 블록의 다이제스트)가 같으면 메시를 공유하고,
노드나 사면체 수가 다르면 다른 메시이며, 그 밖에는 Compare가 ΔT를 그리지 않고 *The older run has no mesh digest, so Studio
cannot tell whether the two meshes are the same; Recompute it to settle this.*라고 말합니다. 메시를 공유하면 보기는 면 노드마다의 온도 차 B − A를 범례와
함께 칠합니다(카드 2의 모든 고정 온도를 10 K 올리면 *ΔT (B − A): 10–10 K · largest |ΔT| 10 K*). 색은 m이 가장 큰 |ΔT|일 때
파랑(−m)에서 밝은 회색(0)을 거쳐 빨강(+m)까지이므로, ΔT = 0은 늘 가운데 회색이고 어디서나 같은 ΔT를 가진 짝은 그 부호로 칠해집니다.
막대 끝은 *−10 K*와 *+10 K*로 읽힙니다. 아니면 *The runs have
different meshes (A: 5,267 nodes, size 0.1 m; B: 3,395 nodes, size 0.12 m). Values are compared; the surface temperature is
not compared point by point.*라고 말합니다. 면 지도를 보관하지 않은 기록의 실행은 *Recompute to compare the surface.*라고
말합니다. 모든 것은 두 기록에서 오며 서버에서 계산하지 않고, 짝은 보기 상태입니다(프로젝트 파일에 없음).
두 메시가 다르면 표 위 한 줄이 값에 대해서도 그렇다고 말합니다: *Different meshes (A: 9,816 tetrahedra, B: 22,015): the
heat-rate rows compare runs on different meshes.*(카드 1, 40 µm, t_ox 10 다음 5 µm). 실행 페이지도 메시가 다른 다른 보관 실행마다
같은 말을 합니다: *Run 1 has a different mesh: 9,816 tetrahedra (this run 22,015).* 편집이 같은 메시 설정(Mesh 1의 요소 크기와 각 특징의 요소 크기, 쓴 그대로)에서 Mesh 1의 추정을 바꾸면
그 줄은 설정이나 추정이 다시 바뀔 때까지 *· changed from 7,900 at the same element size because the geometry changed*를
덧붙입니다(추정은 부분별 내역을 주지 않으므로 형상 말고는 원인을 대지 않습니다). 특징의 요소 크기는 메시 설정이므로 그것을
바꾸면 아무것도 덧붙이지 않으며, 두 추정이 유효 숫자 두 자리로 같게 읽히는 편집도 마찬가지입니다.

**Undo.** 3D 모델은 다른 모델과 따로 문서 기록 하나를 갖습니다(Ctrl+Z와 Ctrl+Y는 보이는 모델을 따름). 확정한 편집마다
한 단계입니다: Enter나 칸을 떠날 때 확정한 칸, 추가, 삭제, 복제, 이동, 층 추가·삭제, 매개변수, 골라서 만든 선택. 서버가
거부한 편집도 기록에 남으므로 Undo로 되돌립니다. 페이지, 트리의 선택, 고른 면, 카메라는 기록에 없습니다.

**파일.** File › Save는 3D 모델 항목과 함께 프로젝트 파일을 버전 2로 씁니다. **File › Export › Model with runs (session
file)…**는 3D 모델만 세션 파일로 씁니다(결정 F2):
`{"format":"openphysics-studio-session","version":1,"application":"model3d","document":{…}}`, 선택적 `view` 객체, 선택적
`runs` 목록(`thermal-steady3d-run-v1` 형식의 기록 최대 10개, 오래된 것부터; 실행이 없는 파일에는 `runs` 키가 없고 전과
바이트까지 같게 씀)과 세션 한도 16 MiB. 프로젝트 파일의 항목이 그 세션이므로 프로젝트도 실행을 담으며, 프로젝트 버전 2는
바뀌지 않습니다. 16 MiB를 넘으면(카드 1을 6.4 µm로 돌린 실행 열 개는 17.7 MB이고, 실행 하나는 표면 맵과 함께
1.77 MB, 맵 없이 2.5 KB입니다) Save와 세션 내보내기는 다른 모델이 쓰는 대화 상자에서 Keep이 맵 없이 쓸 실행을 밝히며 먼저 묻습니다: *Session is 18 MB; the
limit is 16 MiB. Keep the maps that fit and save Run 1 without its surface map? It keeps its temperatures, heat rates and mesh
counts; Recompute brings a map back.*(여럿이면 *… save Runs 1 and 2 without their surface maps? They keep their …*), 단추는 **Cancel**과 **Keep the maps that fit**입니다
(프로젝트 저장에서는 질문이 모델 제목으로 시작합니다). Keep은 세션이 들어가는 동안 맵을 남깁니다. Results에 보이는 실행을
먼저, 그다음 나머지를 최신순으로 남기며, 들어가지 않는 첫 맵부터는 그 순서의 이후 실행을 모두 맵 없이 씁니다. 더 작은 맵이라
들어갈 수 있었던 실행도 마찬가지입니다. Keep은 질문이 밝힌 실행만 맵 없이 씁니다: 그 사이에 바뀌면(다른 실행을 보이거나
실행을 더하면) Save는 새 실행으로 다시 묻습니다. 이 실행들은 `thermal-steady3d-run-v1`의 값만 형식(`"maps":"not kept"`와 맵의 개수,
값·문서·메시와 실행의 경고는 그대로)으로 쓰이므로 형식은 바뀌지 않습니다. 알림이 어떤 실행인지 밝히고(*… Via in a layer stack (3D heat) keeps
values only for Run 1, without maps.*, 세션 파일은 *Maps not kept for Run 1; its temperatures, heat rates and mesh counts were.*),
탭은 맵을 그대로 가집니다. 한도 안에서는 묻지 않고 파일도 전과 바이트까지 같습니다. 다시 열면 그런 실행은 *Recompute this run to
show its surface map.*이라고 알리고, 그 실행과의 Compare는 *Recompute to compare the surface.*라고 합니다. 세션 내보내기는 파일이 어디로 갔는지, 또는 아무것도 쓰지 않았음을
Messages에 알립니다(*Save cancelled; nothing was written.*). 전에는 아무 말도 하지 않았습니다. 저장 이름 대화 상자의 줄, 저장 알림, 열기 알림은 파일이 담은 대로 3D 모델의 실행을 밝힙니다(*The file will hold
Optical waveguide (3 runs) and Via in a layer stack (3D heat) (1 run).*). 어떤 파일에도 없는 실행은 잃기 전에 묻습니다: 다른 프로젝트
파일이나 3D 세션 파일(3D 모델만 바꾸므로 그 모델만 밝힘)의 File › Open은 먼저 *Via in a layer stack (3D heat) (1 run) has a run in no
file. Save project first to keep it.*라고 묻고 **Save project, then open**, **Open without saving**, **Cancel**을 둡니다. File › Open은 둘 다 읽습니다. `application`이 `"model3d"`인
세션은 광학과 다중물리 세션의 버전 규칙보다 먼저 자체 규칙으로 읽으며, 그 규칙은 바뀌지 않습니다(단위 배치 이전의 버전 1
파일은 거부를 유지). 거부는 파일 종류를 밝힙니다: *This model3d session is version 2, newer than this Studio reads (version
1). Open it in a newer Studio.*, *Unknown key "results" in the model3d session.*, *The model3d session holds no document.*,
*The model3d session holds a document that is not format 0.3.*, *The model3d session holds a document without a version 1
geometry block.*, *This model3d session holds a mechanics.thermoelastic3d document, which this Studio does not run; it
runs thermal.steady3d, thermal.transient3d and joule.steady3d documents.*(이 Studio가 실행하지 않는 종류의 문서. 어느 버전이든,
실행 기록이 있든 없든 같음. 종류는 서버 실행 표의 것), *The model3d session has an invalid view.*, *The model3d session has runs that are not a
list.*, *The model3d session holds 11 runs; at most 10 are kept.*, *Run 1 of the model3d session is not a
thermal-steady3d-run-v1 record.* 기록의 `mesh.nodes`나 `mesh.tetrahedra`가 음이 아닌 정수가 아닐 때도 이 마지막 말로
거부됩니다. 실행 페이지가 그 값을 쓰며, 이스케이프한 숫자만 페이지에 닿습니다. 브라우저 복구는 3D 모델의 마지막 사본을 보관합니다([브라우저 복구의 3D 모델](#브라우저-복구의-3d-모델저장소와-캡처)).

**검사.** 측정 전에 미리 정했습니다:

| 검사 | 무엇 | 기준 | 측정 | 위치 |
|---|---|---|---|---|
| W4 | 카드의 목록 면 10개(`stack.sub.domain.x0`, `stack.oxide.domain.y1`, `stack.top.domain.x1`, `stack.top.top`, `via.x0`, `via.x1`, `via.y0`, `via.y1`, `via.z0`, `via.z1`)를 골라 Use for → New selection; 쓴 선택과 손으로 친 목록 이름이 고른 면으로 풀림(서버: `build_mesh3d`를 거쳐 고른 면의 메시 면으로) | 10/10 | 10/10(서버와 브라우저; 보기에서 둘, 면 목록에서 여덟) | `tests/simcase/test_studio_model3d_check.py`, `tools/studio_browser/model3d_builder_browser.mjs` |
| W5 | 형상을 만들 때 검사가 내는 E-3D-COMBINATION 줄기마다(footprint layers만; 다른 특징 옆의 곡선 footprint; 아직 받지 않는 원 extrude; 서로 가로지르는 두 cylinder; 면을 가로지르는 sphere), 그리고 메시 전 거부마다(반올림 줄기, 허용 오차 아래의 E-CONTRACT, E-MESH-ESTIMATE) 문서 하나: Messages에 엔진의 말, Details에 코드, features[i]의 트리 표시(없으면 Mesh 1), Mesh의 이유. 그리고 복합체가 받는 rect extrude는 coverage와 함께 검사되고 아무것도 거부·표시되지 않음 | 100% | 5/5와 3/3(서버와 브라우저), rect extrude 1/1(브라우저). circle_segments는 해당 없음: 검사가 받는 3d 구성 요소에 곡면 특징이 없음 | 같음, 그리고 `tests/simcase/test_studio_model3d_check_mesh.py` |
| W5(곡면) | 검사가 원기둥과 구에 내는 줄기마다 문서 하나: 원기둥이 옆면에 닿음, 옆면을 가로지름, 슬래브를 지나지 않으며 옆면을 가로지름; 구가 옆면에 닿음; 두 구가 닿거나 겹침; 상자 옆의 구; 허용 오차 아래(메시 전 E-CONTRACT); 원기둥의 `circle_segments`(E-KEY-UNKNOWN). 각각 좋은 형상에서 양식으로 편집(`circle_segments`는 파일에서 엶): 엔진의 말 그대로이고 Studio의 말은 없음, Details에 코드, features[i]의 트리 표시(없으면 Mesh 1), 마지막 좋은 형상이 흐려지고 *Last shape that could be formed* 이름이 붙음, Mesh와 Run은 *Fix 1 problem in Messages to mesh*와 *… to run*으로 꺼짐(메시 전 거부: 그 말 그대로, 보기는 흐려지지 않음) | 100% | 8/8(서버와 브라우저; 마지막 형상 이름은 이전 형상 없이 파일에서 연 `circle_segments`에는 해당 없음) | `tests/simcase/test_studio_model3d_check_curved_w5.py`, 브라우저 검사 |
| W9(작업 공간) | Mesh 1이 메시 전에 추정을 보임; 한도의 1.5배에서 Mesh가 거부와 함께 꺼지고 메시 작업을 요청하지 않음; 추정이 `/api/model3d/mesh/estimate`와 같음 | 3/3 | 3/3(서버와 브라우저) | 같음 |
| W11(실행 없음) | Save와 Open 뒤 문서 digest, 프로젝트와 세션; 3D 없는 버전 1 프로젝트는 전처럼 바이트까지 같게 씀 | 같음; 바뀌지 않음 | 같음; 바뀌지 않음 | `tests/simcase/studio_model3d_files.cjs`, 브라우저 검사 |
| W12 | Library, 카드를 연 Model과 그 메시 보기(Mesh 1, Mesh), 1440 × 900과 390 × 844: 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음, Tab으로 면 목록에 닿음; 스크린샷 보관 | 모두 충족 | 모두 충족 | 브라우저 검사 |
| W10 | 문서가 보관한 실행의 문서와 같을 때에만 *No need to run*을 보임, 6 상태: 실행 뒤, 편집, Undo, Redo, *Use this run's inputs*, 프로젝트 Save와 Open 뒤 | 6/6 | 6/6(Undo 한 번이 *Use this run's inputs*를 되돌림) | `tests/simcase/studio_model3d_heat.cjs`, `tools/studio_browser/model3d_heat_browser.mjs` |
| W11(실행) | Save와 Open 뒤, 프로젝트와 세션: 문서 digest, 실행의 값과 면 지도 digest; 3D 없는 버전 1 프로젝트는 전처럼 바이트까지 같게 씀 | 같음; 바뀌지 않음 | 같음; 바뀌지 않음 | `tests/simcase/studio_model3d_files.cjs`, 열 브라우저 검사 |
| W12(결과) | 카드의 Run 1을 Result 보기로(면 온도, 색 막대, 값 표), 1440 × 900과 390 × 844: 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음; 스크린샷 보관 | 모두 충족 | 모두 충족 | 열 브라우저 검사 |
| W13(열) | 키보드만: 카드 열기, 회전, 보기 5, 면 목록에서 `via.z1` 고르기, Use for → Fixed temperature, Temperature 상자에 300 입력(V1)(Messages: *Fixed temperature needs an outer face; via.z1 is inside.*, 문서는 그대로), `stack.top.top` 고르기, Use for → Fixed temperature, 단면 z = 300 µm, Run을 끝까지 | 포인터 이벤트 없음 | 포인터 이벤트 0 | 열 브라우저 검사 |
| W14 | 카드에서 Run부터 그려진 결과까지의 시간, 단면 시간 | 기록만(여기서는 SwiftShader) | 약 0.9 s와 0.1 s | 열 브라우저 검사 |
| F1 | Cylinder(축 *z (fixed)*, cx, cy, r, zmin, zmax)와 Sphere(cx, cy, cz, r) 양식; Studio의 검사는 r > 0과 zmin < zmax만 2D 말투로; 영역에 대한 중심이나 반지름은 서버에 맡김 | 나열한 경우 100% | 100% | `tests/simcase/studio_model3d_shapes.cjs` |
| F2 | Add feature가 Box, Layers, Extrude, Cylinder, Sphere를 내놓음; 카드 2에서 Add → Sphere는 엔진의 말(*sphere 'sphere' touches or crosses via.side …*. 브라우저 검사는 그 글을 페이지가 보낸 문서에 대한 서버의 거부와 비교하므로 엔진의 문장을 따라감)로 거부된 채 보이고, 구는 남아 표시되며 몰래 고쳐지지 않음 | 충족 | 충족(단위와 브라우저) | 같음, 그리고 열 브라우저 검사 |
| W6-UI | 카드 2: 작업 공간의 Run이 끝나고, Run 1의 값 표가 페이지의 행으로 `/api/model3d/runs/{id}/values`와 같음 | 1/1 | 1/1(z0 −31.7515 W, z1 31.7515 W; 1D 병렬 전도 추정은 31.99 W이며, 내접 n각형이 조금 작음) | 열 브라우저 검사 |
| W11(카드 2) | 실행 하나를 가진 카드 2, 프로젝트(카드 `via-slab-3d`)와 세션의 Save와 Open: 문서, 값, 면 지도 digest; 3D 없는 버전 1 프로젝트는 그대로 | 같음; 바뀌지 않음 | 같음; 바뀌지 않음 | 열 브라우저 검사 |
| W12(카드 2) | 카드 2가 있는 Library, 그 Model, Mesh view, Result, 1440 × 900과 390 × 844: 콘솔 오류·CSP 위반 없음, 캔버스 그려짐, 390에서 가로 스크롤 없음, Tab으로 면 목록, `via.side`의 이름에 표시 안내; 스크린샷 보관 | 모두 충족 | 모두 충족 | 열 브라우저 검사 |
| W13(카드 2) | 키보드만: 카드 2, 회전, 보기 5, 면 목록에서 `via.side`, Use for → Fixed temperature, Temperature 상자에 300 입력(V1)(*Fixed temperature needs an outer face; via.side is inside.*, 고정 온도는 여전히 `z0`과 `z1`), Run을 끝까지. Use for는 곡면에도 나오며, 곡면으로 선택을 만드는 것은 전처럼 거부됨 | 포인터 이벤트 없음 | 포인터 이벤트 0 | 열 브라우저 검사 |
| W14(카드 2) | Run부터 그려진 결과까지, 단면 x = 0 | 기록만(여기서는 SwiftShader) | 약 0.8 s(Mesh 1이 이미 메시됨)와 0.1 s | 열 브라우저 검사 |
| E1 양식 | 압출 양식: Add feature → Extrude, 단면 선택, 길이로 된 각 단면의 필드, 크기와 무관한 범위 확인, 꼭짓점 추가와 제거(3–12개), 트리 행, Undo, 단면 필드가 쓰는 매개변수 | 나열한 경우의 100% | 100%(양식 테스트 14개) | `tests/simcase/studio_model3d_extrude.cjs`, `studio_model3d_extrude_view.cjs` |
| W4(압출) | 사다리꼴, 삼각형, 변 이름이 있는 오목 다각형 압출: 이름 하나가 혼자 고르는 면마다 고르고 Use for → New selection. 쓰인 선택과 손으로 친 그 이름이 고른 면으로 풀림 | N개 중 N개 | 11/11, 10/10, 12/12(서버와 브라우저. 각 문서의 나머지 한 면은 자기만의 이름이 없음). 배경 재료가 없을 때 6/6, 기운 옆면을 보기에서 직접 고름 | `tools/studio_browser/model3d_extrude_browser.mjs` |
| W5(압출) | 압출이 관여하는 줄기마다 문서 하나: 압출한 원, 압출 옆의 footprint layers, 원기둥 옆의 다각형 압출, 구 옆의 사다리꼴 압출, 압출 옆면의 `circle_segments`, 한 double로 반올림되는 압출의 두 값, 메셔 허용 오차보다 작은 조각. 엔진의 말 그대로(테스트 시점에 엔진과 비교), Details 아래 코드와 경로, `features[i]`의 트리 표시(넷은 압출, 하나는 layers 피처), 아니면 Mesh 1 | 100% | 7/7(서버와 브라우저) | 압출 브라우저 검사 |
| W11(압출) | 슬래브 층 둘과 사다리꼴 압출을 양식에서 고친 모델: 프로젝트와 세션의 Save와 Open 뒤 문서 다이제스트, 실행이 없을 때와 하나 있을 때 | 같음 | 같음 | `tests/simcase/studio_model3d_extrude.cjs`, 압출 브라우저 검사 |
| W12(압출) | 그 모델을 1440 × 900과 390 × 844에서: 콘솔 오류와 CSP 위반 없음, 캔버스가 그려짐, 390에서 가로 스크롤 없음(다각형의 꼭짓점 행이 있을 때도), Tab으로 면 목록에 닿음. 스크린샷 보관 | 모두 충족 | 모두 충족(Tab 36번과 35번 뒤 면 목록) | 압출 브라우저 검사 |
| W13(압출) | 키보드만: Add feature → Extrude, 단면을 Trapezoid로, 필드 입력, 단면을 Polygon으로, Add vertex와 꼭짓점 입력, Undo와 Redo, 면 목록에서 `extrude.top`, Use for → New selection, Mesh 1 → Mesh로 메시 보기까지 | 완료, 포인터 이벤트 없음 | 완료, 포인터 이벤트 0 | 압출 브라우저 검사 |
| Mesh와 Run(압출) | 사다리꼴 압출 하나, 그리고 슬래브 층 둘에 걸친 것: 메시의 모든 겉면·경계면 삼각형에 표시 면이 있고 그 이름이 삼각형을 담는 부분 표면(문서의 숫자에서 계산)과 같음. 300 K와 301 K의 실행은 균형이 맞고, 전도도가 하나면 정확한 선형 장 | 불일치 0, 상대 잔차 1e-10 이하, 1e-10 K 이하와 1e-9 이하 | 삼각형 1592개와 2135개 중 0, 충족, 5.7e-14 K와 1.7e-16 | `tests/simcase/test_studio_model3d_extrude_mesh.py` |
| C3-1 | Compare, 카드 2의 Run 1과 2: 값 표의 모든 칸이 두 실행의 `/values` 응답과 문서에 대한 짝 도우미(A, B, B − A)와 같음 | 100% | 40/40칸 | 비교 브라우저 검사 |
| C3-2 | 다른 입력, 세 짝: 경계(Run 1 → 2), 메시 크기(2 → 3), 없음(1 → 1) | 목록이 정확히 같음 | 3/3 | 비교 브라우저 검사; node |
| C3-3 | 메시가 다르다는 알림: 공유 메시면 없고 ΔT 지도; 다른 메시면 알림과 지도 없음 | 2/2 | 2/2 | 비교 브라우저 검사; node |
| C3-4 | ΔT 범례가 두 `/surface` 응답에서 바로 계산한 것과 같음 | 같은 글 | 같음 | 비교 브라우저 검사 |
| C3-5 | 중첩: 모든 고정 온도를 + 10 K한 카드 2; 노드 전체의 \|T_B − T_A − 10 K\| 최대와 \|q_B − q_A\|/\|q_A\| | ≤ 1e-8 K; ≤ 1e-9 | 9.1e-13 K; 6.2e-13과 4.0e-13(범례 *10–10 K*) | `test_studio_model3d_compare_superposition.py`; 비교 브라우저 검사 |
| C3-6 | Compare에서 키보드만(탭은 Enter, 고르개는 화살표), 1440 × 900과 390 × 844, 실행 하나 | 포인터 이벤트 0; 콘솔 오류·CSP 위반·가로 스크롤 없음; *Compare needs two runs of this 3D model.* | 요구대로 | 비교 브라우저 검사 |
| PX2 | (a) 카드 1: W4의 면 10개를 하나의 이름 있는 선택에 하나씩 더함(첫 면은 Use for → New selection, 그다음 Add picked face); 더할 때마다(k) 쓴 선택의 서버 면이 손으로 친 `{"boundary": {"any": W4[0..k]}}`의 면과 같음. (b) 카드 1(meshloom): W4의 바깥 면 4개를 한 Fixed temperature(300 K, z0의 값)에, 손으로 친 any와 같고 키 하나; `via.x0`는 종류의 말로 거부되고 문서는 그대로; 그다음 Run. (c) 카드 2(builder)와 (d) 단독 layers 문서(extrude): Fixed temperature 1 + 고른 면 둘: 면마다 같은 값의 키 하나, 트리 행 하나. node: 세 경로의 더하기·빼기 도우미, 한 면으로 돌아가기, 묶는 규칙, 중복 거부 | (a) 10/10; (b) 4/4, 1/1, Run 완료; (c) 1/1; (d) 1/1; node 8/8 | (a) 10/10; (b) 4/4, 1/1, *Heat rate through fixed_temperature_2*(이제 *Heat rate through Fixed temperature 2 (fixed_temperature_2)*: 특징의 이름과 키); (c) 키 `z0`, `x0`, `y1`; (d) 키 `z0`, `left`, `top`; node 8/8 | `tests/simcase/studio_model3d_y6b.cjs`, `tools/studio_browser/model3d_y6b_browser.mjs` |
| W13 | 키보드만: 카드 열기, 회전, 보기 5, 면 목록에서 `via.z1` 고르기, Use for → New selection; 그다음 Mesh 1, 크기 8 µm, Mesh, Cancel meshing, Tab으로 Messages의 취소 줄에 닿음, 서버에서 작업이 *cancelled*, 크기 40 µm, 다시 Mesh해 메시 보기까지 | 포인터 이벤트 없음 | 포인터 이벤트 0 | 브라우저 검사 |

순수 도우미(`workspace-model3d.mjs`)는 `tests/simcase/studio_model3d_builder.cjs`가, 열·Run·Results는
`tests/simcase/studio_model3d_heat.cjs`가 검사하고, 브라우저 검사는 트리의 행과
말도 서버 응답과 비교합니다. 브라우저 검사는 로컬입니다(실행 가능한 Chromium과 Playwright, CI에는 없음). 실행 중인
Studio에 대해 `node tools/studio_browser/model3d_builder_browser.mjs http://127.0.0.1:8765 out-dir`로, 열 검사는
`node tools/studio_browser/model3d_heat_browser.mjs http://127.0.0.1:8765 out-dir`로 실행합니다. Compare의 순수 도우미
(`workspace-model3d-compare.mjs`)는 `tests/simcase/studio_model3d_compare.cjs`가 검사하고, 그 브라우저 검사는
`node tools/studio_browser/model3d_compare_browser.mjs http://127.0.0.1:8765 out-dir`로 실행합니다.
면 도우미의 테스트(`tests/simcase/studio_model3d_y6b.cjs`)는 카드 1, 카드 2, 단독 layers 문서와 테스트가 쓰는 편집한 문서마다(기록마다 그 문서를 밝힘) 서버 자신의 검사 응답을 읽으며,
이 응답은 `python tests/simcase/model3d_check_answers.py`가 `tests/simcase/studio_session_fixtures/model3d-check-*.json`에
기록합니다. `tests/simcase/test_studio_model3d_check_fixtures.py`는 기록한 응답마다 아직 서버의 것과 같은지 확인합니다. 브라우저 검사는 정해진
시간이 아니라 페이지 자신의 상태를 기다립니다: Messages는 `data-m3-state`(`checking` 또는 `checked`)와 `data-m3-checks`(그때의 모델에
대해 답한 검사 수)를 가집니다.

페이지의 몇몇 호출 자리는 브라우저로만 닿습니다: 지금의 node 테스트 묶음에는 DOM이 없어서 그 테스트는 페이지의 보기 모듈을
돌리지 않습니다. 그 자리를
지키는 것은 `model3d_faces_browser.mjs`의 행뿐입니다: Use for → Fixed temperature와 Add fixed temperature의 면당 거부
(`one-fixed-per-face`, `named-selection-lock`), Use for → New selection의 커밋 보호(`new-selection-guard`)와 Add picked face,
Use for → Fixed temperature의 커밋 보호(`changed-while-checking`), 현재 응답에서 얻는 페이지의 경로(`route-from-check`,
`fixed-page-without-route`), 열린 노드 따라가기(`follow-feature`, `selection-page-follows`), 현재 형상의 메시나 실행에서만 면 밝히기
(`current-geometry-highlight`). 그 자리가 부르는 순수 함수(`fixedOwnerProblem`, `staleEdit`, `answeredRoute`, `followedNode`,
`meshIsCurrent`, `runIsCurrent`)에는 node 테스트가 있습니다.

어느 CI 작업이 어느 검사를 돌리는지: node 테스트(`node --test tests/simcase/*.cjs`)는 `.github/workflows/validate.yml`의
`linux-py312` 작업(단계 *Check all Studio JavaScript contracts*)에서, Python 테스트는 그 `linux-py312 tests (n/16)`과
`installed-tests (n/16)` 작업에서 돕니다. 3D 브라우저 스크립트 중 CI가 돌리는 것은 고정 온도와 선택의 면을 보는
`model3d_faces_browser.mjs` 하나로, 필수 `tests` 검사가 요구하는 `.github/workflows/validate.yml`의 `studio-3d-faces-browser` 작업에서 돕니다.
다른 3D 브라우저 스크립트(`tools/studio_browser/model3d_*_browser.mjs`)는 위처럼 로컬 Studio에 대고 손으로 돌리며, 쉼표로 나눈 행 목록을
줄 수 있습니다. CI가 돌리는 브라우저 스크립트는 `studio_workspace_browser.mjs`, `studio_multiphysics_browser.mjs`,
`studio_multiphysics_session_browser.mjs`, `studio_project_browser.mjs`(`.github/workflows/platform-install.yml`의 `platform-install`
작업, shard `workspace`)와 `studio_thermal_browser.mjs`(`linux-py312`의 단계 *Build sdists and validate installed wheels*에서
`tools/check_distributions.py`)입니다.

## 첫 광학 해석

1. **Library → Optical waveguide**를 선택합니다(시작 화면이며 탭 이름은 **Library**). (Heated silicon waveguide 카드는
   대신 열과 광을 결합한 모델을 엽니다. [다중물리 모델](#다중물리-모델-열--광-모드)을 보십시오.)
2. **Geometry**에서 코어를 숫자로 편집하거나 코어·가장자리를 드래그합니다.
   슬랩·슬롯·클래딩·구멍은 사각형·원·다각형을 추가해 만들고 형상마다 재료를 고릅니다.
   실리카 배경은 유지됩니다. 사각형의 **Width**를 바꾸면 가로 중심이 유지되고(Left x가
   변화량의 절반만큼 움직임) **Height**를 바꾸면 아래 변이 유지되므로, y = 0에 놓인 코어는
   그 자리에서 가운데를 지킵니다. 가운데를 지키면 계산창을 벗어나지만 왼쪽 변을 지키면 들어가는 경우에는
   Width가 왼쪽 변을 지키고 Messages가 그렇게 말합니다: *Width set to 3000 nm. Left x kept at −1500 nm:
   centred, the shape would leave the window.* (Left x −1500, Bottom y −1200, Width 3000, Height 700 순서로 입력한
   3000 nm 기판은 (−1500, −1200)에 놓인 3000 × 700 nm 사각형). Width는 입력란에 포커스가 들어왔을 때의 형상에서
   계산하므로 입력 도중의 숫자가 형상을 옮기지 않습니다. 어느 쪽으로도 들어가지 않는 크기는 기존 규칙대로
   거부되며, 거부된 값은 입력란에 남아 같은 형상의 다른 값이 바뀔 때 다시 적용을 시도합니다. 이전에
   저장한 프로젝트는 저장된 좌표를 그대로 씁니다. 단계 표시줄의 **4. Study**에는 *Ready to run*이,
   현재 입력의 결과가 생기면 *Run complete*가 나오고, 옆의 파장(예: **λ 1550 nm**)은 파장 입력란을
   여는 버튼이며 이름은 *Wavelength 1550 nm, edit*입니다. 필요하면 **Physics › Optical modes**(설정 제목도 *Optical modes*) 또는 Study 실행
   설정에서 파장을 바꿉니다. **Modes to find**처럼 두 곳은 같은 입력란이며, **Study → Edit wavelength**와
   단계 표시줄의 파장은 Optical modes의 그 입력란에 포커스를 둔 채 엽니다. Study 설정은 Results가 어느
   실행을 보여 주든 다음 실행이 쓸 입력도 밝힙니다: *Next run uses 700 × 300 nm · Silicon · λ 1550 nm ·
   core mesh 30 nm · Modes to find 2*. **Also compute group index**를 켜면 *· group index on*이 붙습니다.
   리본은 **Run study** 옆에 다음 실행이 무엇을 하는지, 그리고 이 탭에 있으면 마지막 비교 가능한 실행이 얼마나 걸렸는지
   밝힙니다(round 18; round 17은 느리게 하는 선택만 밝힘): *Open boundary · 2 modes · 2 searches · group index on (3 solves) ·
   last such run 3:40*. 경계(*Closed window* 또는 *Open boundary*), **Modes to find**(*4 modes*, *1 mode*; round 28 G2부터, 작업 줄이
   밝히는 것처럼 밝혀서 슬래브 바로 가기가 4로 정한 개수가 다음 실행 전에 보임), 열린 경계의 검색 수(*1 search* 또는 *2 searches*), 풀이를
   늘리는 선택과 그 마지막 뒤의 풀이 수(*group index on*, 열린 경계의 *PML check on*: 모드마다 많아야 한 번 더 풂; 둘 다면
   *group index on · PML check on (5 solves)*), 탭에 시간이 있는 비교 가능한 실행이 있으면 그다음 *last such run m:ss*입니다. round 20부터 그런 실행이 없으면 시간 부분이 없습니다(*Closed window · 2 modes*): round 19의 *no timed run in this tab yet*(그 전에는 *no earlier run*)은 시간을 잰 실행이 무엇이냐는 물음을 낳았고, 탭에서 다른 경계나 군굴절률 상태로 계산한 실행 옆에서 맞지 않았습니다. 비교 가능한
   실행은 경계 종류와 군굴절률 상태가 같은 실행이며, 그 시간은 이 탭에서 작업 시작부터 결과까지의 실제 시간으로 이 탭의
   실행에만 보존됩니다: 연 실행과 복원한 실행에는 없고 어떤 파일에도 담기지 않습니다. round 23(E3)부터 군굴절률이 켜져 있으면
   시간 부분은 이 탭에서 경계 종류가 같은 가장 새 실행(군굴절률 상태와 무관)으로 낸 어림값입니다: 그 실행도 군굴절률을 계산했으면
   그 시간, 아니면 그 시간의 세 배(군굴절률은 풀이 두 번을 더함), *Open boundary · 2 modes · 2 searches · group index on (3 solves) ·
   about 3 min*(1분 30초 미만이면 *about 20 s*). 그런 실행이 없으면 어림값도 없습니다(round 20 규칙). round 24(B5)는 비교할 열린
   실행이 파일에서 연 것뿐이던 P04의 경우를 확인했습니다: 버전 15 이하의 세션 파일과 그런 파일의 브라우저 복구 기록은 실행마다
   완료 시각을 담지만 실제 시간은 담지 않으므로 그런 실행에는 시간이 없습니다. 어림값은 그 실행을 건너뛰고 이 탭에서 시간이 있는
   더 오래된 실행을 쓰며, 없으면 어림값을 보이지 않습니다. [세션 버전 16](#광학-세션-파일버전-16)부터는 열린 경계 실행이 파일,
   프로젝트 파일, 브라우저 복구에 시간을 담습니다: 그런 파일에서 열거나 더하거나 복원한 실행은 시간이 있어 이 탭의 실행처럼
   셉니다(Resume으로 다시 따라간 실행은 서버의 계산 시간만 담고, 줄은 그 값을 씀). 닫힌 실행의 실제 시간은 여전히 이 탭에만
   보존됩니다. 선택이 켜져 있는 동안 줄
   옆에 **Turn off group index** 버튼이 있습니다. 선택 자신의 편집이라(Undo로 되돌리고, Messages는 확인란과 같은 말을 함) 그
   뒤 줄은 선택이 꺼진 때처럼 읽힙니다. 군굴절률은 계속 입력입니다: 어떤 실행도 그것을 끄지 않습니다. round 23 테스터들은
   실행마다 그것을 켜 둔 채 열린 실행을 3:20–4:00 동안 *Computing job … 2:00*만 보며 기다렸습니다. 2026-11-24에 T18 열린 실행은
   군굴절률 없이 68 s, 함께 199 s 걸렸습니다. 가열 모델에는 군굴절률이 없어 그 줄은 그대로입니다. 이 줄은 크기가 고정된 상자에 있어
   바뀌어도 리본이 움직이지 않습니다(round 23: 아래 슬래브 경고에 자리가 더 필요할 때는 예외). 군굴절률이 켜진 채 **Open boundary**를 고르면 Messages에 경고가 붙습니다: *Group index
   is on: open-boundary runs with it take about three times as long.* 선택은 작업 사이에도 그 상태를 유지합니다. round 31(K2)부터
   군굴절률이 이어져 켜져 있으면(이 탭에서 마지막으로 완료된 실행 전부터 켜져 있었고 그 뒤 끄지 않음), 열린 경계의 **Run study**는
   먼저 대화상자 *Group index is still on*으로 묻습니다: *This open-boundary run with group index takes about 3 min (3 solves).*(줄의
   어림값, 없으면 *… about three times as long (3 solves).*)와 **Run with group index**(설정대로 실행), **Turn off group index and
   run**(확인란 자신의 변경 뒤, 확인란을 끄고 Run study를 누른 것과 같은 실행: 같은 문서, 값, 기록), **Cancel**(Escape도 같음,
   아무것도 실행하거나 바꾸지 않음). 초점은 첫 버튼에서 시작합니다. 마지막으로 완료된 실행 뒤에 군굴절률을 켰을 때, 닫힌 창(아래
   슬래브 질문만 물을 수 있음), 다중물리 모델에서는 묻지 않으며, 두 질문이 한 실행에 함께 나오는 일은 없습니다. round 31 테스터들은
   한 작업에서 군굴절률을 켰고, 다섯 중 둘이 그 뒤 작업이 요구하지 않은 약 4분짜리 열린 경계 실행을 켠 채로 돌렸습니다.
   코어 메시 크기는 **Mesh**에서 바꿉니다.
3. 필요하면 **Mesh**를 생성하고 **Study → Check inputs**로 문서를 점검합니다.
   두 동작은 광학 장을 계산하지 않습니다. 필요 시 솔버 JSON도 확인·내보내기 합니다.
4. **Run study**를 누릅니다. 기다리는 동안 모델을 바꿔도 결과는 실행 당시
   입력을 유지합니다. Stop waiting은 상태 조회만 중단합니다. 입력을 바꾸면 완료 메시지가
   바뀌므로, 완료 메시지가 바뀐 입력을 설명하는 일은 없습니다. 실행 배너(*Optical run complete…*, 실행
   중에는 **Stop waiting**)는 보기 제목 줄의 일부로 보기 제목(*Results*, *Comparison*) 뒤에 놓여 어떤 제목이나
   컨트롤도 가리지 않고, 그 줄의 높이가 그대로이므로 나타나거나 사라질 때 패널을 움직이지 않습니다.
   *Optical run complete…* 배너는 보인 뒤(결과 페이지를 그린 뒤) 6초 뒤에, 또는 그보다 먼저 클릭, 탭이나 키 입력이 있으면 그때 사라지며,
   Messages에는 같은 말이 남습니다. 도크 제목, 상태 표시줄, 제목 표시줄과
   단계 막대는 보고 있는 실행(고른 실행)을 번호와 이름으로 가리킵니다: 실행 뒤에는 *Run 1 · solved
   from the current inputs*(상태 표시줄은 *press Run to solve again*을 덧붙임), 보고 있는 실행의 입력이
   다르면(편집 뒤나 이전 실행을 골랐을 때) 두 기하를 모두 밝혀 *Run 1 · design A 600 × 300 nm · current
   inputs 700 × 300 nm*. 형상이 여럿이면 실행 목록처럼 이름과 크기로 밝힙니다: *Run 6 · Core 500 × 220 + Substrate 3000 × 700 nm*(round 17; 전에는 *2 shapes*)(기하가 같으면 다른 설정을 두 개까지: *· current inputs differ: Wavelength 1550 →
   1310 nm*)(상태
   표시줄은 다른 실행이 현재 입력을 가지면 현재 입력의 출처를 *current inputs from Run 2 · Design B*로 밝히고(round 18;
   전에는 *Run 2 has them*), 아니면 *press Run to compute them*을 덧붙임)이며, 입력을 편집하지 않았으면 Results와 Compare에서 제목 표시줄이 *viewing Run 1 · design A
   (other inputs)*를 덧붙여 그 차이가 저장하지 않은 편집으로 읽히지 않게 합니다(Model 탭의 제목은 현재
   입력만 설명함). 편집, Undo나 Redo 뒤에 현재 입력과 스터디 설정(기하, 재료, 파장, 메시, Modes to find, 군굴절률,
   경계와 검색 목표)이 어떤 실행과 같으면 Messages가 편집 메시지 뒤에 가열 모델의 문장 *No need to run: Run 5 already
   has these results. Run study adds a copy with the same values.*와 **Show Run 5**를 붙입니다. 그 버튼은 입력을
   바꾸지 않고 그 실행을 Results에 보입니다(round 18). round 20부터 그때 편집 메시지는 자기 문장만 남기고 실행하라는
   요청을 뺍니다(*Modes to find set to 3. No need to run: Run 6 already has these results. …*). 어떤 실행과도 같지 않은
   편집은 *… Run explicitly to compute new results.*를 그대로 둡니다. Run study는 눌리면 그래도 실행합니다. 고른 실행의 Inputs 행 아래 **Use this run's inputs**는 그 실행의 입력(Modes to find와
   군굴절률 선택 포함)을 묻지 않고 바로 현재 입력으로 불러옵니다. 실행은 그대로 남기 때문입니다. Messages는 바뀌는
   설정만 이전 → 이후로 밝힙니다(*Current inputs set from Run 1 · design A: Width 700 → 600 nm · Modes to find
   4 → 2. The next run uses them; Undo takes them back.*). 같은 문구는 다음 입력 편집까지 실행 패널의 버튼이
   있던 자리에도 남습니다. 입력
   편집 하나이므로 **Undo**가 Modes to find와 군굴절률 선택까지 모두 되돌리고 **Redo**가 다시 적용합니다. 실행 전에는 *Nothing is
   computed until you press Run*과 *Optical adapter ready · explicit Run required*입니다. 실행 번호는 탭이 열려 있는 동안 바뀌지 않습니다(round 17). 새 실행은 지금까지 쓴 가장 큰 번호 + 1을 받으므로,
   실행 20개 한도가 가장 오래된 고정되지 않은 실행을 내보내도 나머지는 번호를 유지하고, Messages가 내보낸 실행을
   밝힙니다(*Run 3 (closed · 4 modes · 700 × 300 nm) was dropped: up to 20 runs are kept; pin a run to keep it.*;
   Add runs from file도 내보낸 실행을 같은 방식으로 밝힙니다). round 23(E4)부터 내보내기 문구는 모두 실행 목록 라벨과 같은
   부분으로 실행을 부릅니다: 경계(*closed*, *closed near 2.46*, *open (PML 1 µm)*), 2가 아닐 때의 Modes to find, *n_g*, 그리고
   형상. 그래서 *Run 4 (closed · n_g · 600 × 300 nm)*는 목록의 *Run 4 · closed · n_g · 600 × 300 nm · Silicon*입니다(그 전에는
   *Run 4 (600 × 300 nm · 2 modes)*). Run study 옆 줄, 내보낸 문구, 바꾸기 버튼, Pin 알림 모두 그렇고, 가열 모델은 자기 이름을
   그대로 씁니다. round 18부터 실행 20개가 있고 하나라도 고정되지 않았으면
   **Run study** 옆 상자가 실행 전에 알립니다: *If you run: drops Run 3 (closed · 4 modes · 700 × 300 nm) · pin it to keep it*(round 20;
   전에는 실행이 진행 중인 듯 *Running drops …*였음)와
   **Pin Run 3**. 그 버튼은 그 실행을 고정하고 줄을 다음 고정되지 않은 실행으로 옮기거나 없앱니다. round 22(V4)부터
   Messages는 그 대신 다음 결과가 내보낼 실행을 밝힙니다: *Run 3 pinned. If you run: drops Run 4 (closed · 4 modes · 700 × 300 nm) ·
   pin it to keep it*(실행이 계산 중이면 *Run 3 pinned. When this run finishes, Run 4 (…) is dropped*). 내보낼 실행이 없을
   때만 평소의 고정 메시지입니다.
   round 21부터 현재 입력이 어떤 실행의 입력과 같아 Messages가 *No need to run: Run 6 already has these results*라고 적는
   동안 이 줄은 숨고, 입력이 모든 실행과 달라지면 돌아옵니다(아래 가열 모델의 줄도 그 모델에 같은 규칙을 따름).
   round 21부터 **Run study**는 바로 시작합니다: round 19와 20이 그런 실행 전에 보이던 대화 상자(*Running drops Run 3 …*와
   Pin Run 3 and run, Run, Cancel, 그리고 *Waiting for your answer* 문구)는 없어졌습니다. 답을 기다리던 실행은 사용자가
   다른 곳을 보는 동안 아무것도 계산하지 않았기 때문입니다. 실행이 계산하는 동안 줄은 *When this run finishes, Run 3
   (closed · 4 modes · 700 × 300 nm) is dropped*로 읽히고, 그때도 **Pin Run 3**가 동작합니다: Run 3를 남기고, 줄은 다음 고정되지 않은
   실행이 있으면 그것을 밝힙니다. 고정하면 결과가 내보내야 할 수보다 고정되지 않은 실행이 적어질 때(마지막 고정되지 않은 실행:
   결과에 그 자리가 필요함)는 Pin이 없습니다. 내보내기는 결과가 도착할 때만, 그때의 가장 오래된 고정되지 않은 실행에 일어납니다.
   Messages는 실행 자신의 메시지 뒤에 *Run 3 (closed · 4 modes · 700 × 300 nm) was dropped*를 덧붙이고, 새 결과 말고도 고정되지 않은
   실행이 있으면 **Keep Run 3, drop Run 4 (closed · 4 modes · 700 × 300 nm) instead** 버튼을 둡니다(Run 4는 그런 실행 중 가장 오래된
   것). 버튼은 Run 3를 제자리로 되돌리고 Run 4를 내보냅니다: *Run 3 (…) is back; Run 4 (…) was dropped instead.*, 그 뒤 버튼은
   더 없습니다. 앞선 다른 실행이 모두 고정되어 있으면 바꿀 실행이 없고, round 22(V4)부터 문구가 그 까닭을 말합니다: *Run 3 (…)
   was dropped; every other earlier run is pinned, so no other run can be dropped instead*. 탭은 실행을 20개보다 많이 두지 않습니다([실행 보관](#실행-보관-값과-필드) 전에는 여섯 개). 버튼은 다음 Run study가 시작되거나 실행 목록이 바뀔 때(파일 열기,
   세션 복원, 파일에서 실행 추가, Start new)까지 동작하고, 지난 버튼은 아무것도 하지 않고 사라집니다. 메모리에만 있습니다.
   Add runs from file은 내보낸 실행을 여전히 위 문장으로 밝힙니다. 실행 보관부터 한도는 실행 20개이며, 그 필드는 하나의 예산 안에서 보관합니다([실행 보관](#실행-보관-값과-필드)). [세션 버전 12](#광학-세션-파일버전-12)부터
   파일과 브라우저 복구는 번호가 목록 안 자리와 다를 때 번호를 담고, File › Open, Open project, Restore는 그 번호를
   유지합니다: 가장 큰 번호가 8인 파일 뒤의 다음 실행은 Run 9입니다. 이전 버전 파일은 파일 순서대로 1부터 번호를 매기고,
   파일에서 추가한 실행은 가장 큰 번호 다음부터 이어집니다(*Added Run 2 and Run 4 of design-b.json as Run 9 and Run 10.*).
   열기나 복원의 어떤 메시지도 번호에 대해 말하지 않습니다(round 19는 열 때마다 *Runs are numbered from 1 in this tab;
   …*라고 했음): 버전 12 이전에 쓴 세션은 실행 번호를 담지 않으며, 그 실행은 파일 안 자리로 번호가 매겨집니다. Studio는
   그 번호가 정확할 때만 이전 버전을 씁니다.
   이 탭이 계산하지 않은 현재 실행은 그 출처를 밝힙니다: Open session 뒤에는 *Run 2 · read from
   file, not recomputed*, 복구 뒤에는 *Run 2 · recovered from this browser, not recomputed*이며
   상태 표시줄은 *has the results of the current inputs*를 덧붙입니다(round 20; 전에는 이미 결과가 있는 실행 옆에서
   *press Run to compute it here*라고 요청했음). 실행 목록 항목은 실행을 번호와 이름으로
   가리키고(*Pinned · Run 1 · design A · closed · 600 × 300 nm · λ 1550 nm · 3:50:12 PM*) 시각은 초까지 나옵니다.
   Compare의 선택 목록과 제목도 실행을 같은 방식으로 가리킵니다. 형상이 여럿인 실행은 처음 세 형상의 이름과
   크기를, 그 뒤는 *+N more*로 적습니다. 모든 실행 이름은 실행 번호와 이름 바로 뒤에 경계 태그 *closed* 또는
   *open (PML 1 µm)*을 둡니다(실행 목록, Compare 선택 목록, Compare 제목, n_eff 표의 실행 줄). 선택 목록에서
   이름이 잘려도 경계가 보입니다: *Run 7 · open (PML 1 µm) · Core 500 × 220 + Substrate 3000 × 700 nm · Silicon ·
   λ 1550 nm*. round 21부터 경계 태그 뒤에 연구가 기본값과 다르게 계산한 것을 적어 같은 설계의 두 실행을 구별합니다:
   Modes to find가 2가 아니면 *· 4 modes*(*· 1 mode*), 군굴절률을 계산했으면 *· n_g*: *Run 7 · open (PML 1 µm) · 4 modes ·
   n_g · Core 500 × 220 + …*. 둘 다 형상 앞에 오므로, 이름보다 좁은 선택 목록이 끝에서 자르더라도(전체 이름은 제목 텍스트)
   보입니다. Compare는 가장 새 실행 두 개로 열리며,
   오래된 쪽이 A, 새 쪽이 B입니다(방금 계산한 실행이 B). Compare에서 고른 쌍이나 두 실행 모두 이름이 있는 쌍은 새
   실행이 생겨도 유지됩니다. 직접 고른 쌍이면 Compare에 *Run 5 is newer than this pair · Compare Run 5 with B*가 나오고
   그 버튼은 가장 새 실행(B)을 그 쌍의 B(A로)와 비교하며, 그 쌍이 저절로 바뀌는 일은 없습니다. 두 실행에 이름이 있어서만
   유지된 쌍이면 대신 동작 하나를 제안합니다(round 24, B4): *Run 7 is newer than this pair · Compare the two newest: Run 6
   and Run 7*. 이 버튼은 새 실행이 생겼을 때처럼 가장 새 두 실행을 보여 줍니다(동작 하나로 가장 새 쌍에 닿으므로 그 옆에
   *Compare Run 7 with B*는 두지 않습니다). 프로젝트 파일은 그 쌍을 저장하고 열면 그 쌍을 다시 보여 줍니다. 파일에서
   읽은 쌍이 가장 새 두 실행이 아니면 고른 쌍으로 봅니다. 다만 두 실행 모두 이름이 있으면 이름 때문에 유지되는 쌍으로 보므로
   (round 25, A3), 새 실행 뒤 Compare는 위와 같이 *Compare the two newest: …*를 제안합니다. 실행 목록은 새 실행이 위에 오므로 Compare에서는
   두 카드 끝에 *Compare A*, *Compare B* 배지가 붙습니다(*· Compare A*, *· Compare B*로 읽힘). 고른 실행이 사라지면 둘 다 그 쌍으로 돌아갑니다.
   고른 것으로 보이는 실행 카드는 정확히
   하나입니다(포인터가 올라간 다른 카드는 테두리만 바뀜). Compare에서 실행 목록의 실행을 누르면 그 실행을
   고르고(Run name과 실행 명령이 그 실행에 적용됨) Compare는 그대로 남습니다. A와 B는 그림 위의 선택
   목록으로 고르고(보조 기술에는 *Run A*, *Run B*라는 이름이며 전체 실행 이름이 제목으로 붙습니다, round 17. round 31(K3)부터 보이는 이름표도 *Run A*, *Run B*입니다. 전에는 *A*, *B*였고 테스터 다섯 중 셋이 실행 고르는 법을 찾지 못했습니다. 1440 × 900과 390 × 844에서 가로 스크롤 없음), 목록 아래 **Open Run 1 · design A in Results**가 고른 실행을 Results에서 보여 줍니다.
   입력 오류, 진행 중인 계산이나 작업, 지원하지 않는 입력처럼 Run을 막는 것이 있으면 도크 제목은
   상태 표시줄의 문구를 그대로 씁니다.
5. **Run name**을 입력하고 Enter를 누릅니다. 이름을 붙인 실행은 고정되어 새 실행이 교체하지
   않습니다. 별도의 Pin 버튼은 없으며, **Unpin this run**으로 해제하고 Run name에서 Enter를 누르면 이름 붙은
   실행을 다시 고정합니다. 모델을 변경해
   다시 실행한 뒤 **Compare**에서 A/B, 짝지어진 모드, 성분, probe와 단면을 선택합니다.
   두 장(field) 그림이 먼저 나오고, 제목은 쪽과 실행으로 이루어집니다(A 쪽의 *A*라는 이름의 실행은
   이름을 두 번 쓰지 않음). 그림은 같은 실행에 Results가 그리는 창(코어를 가운데 둔 창)을 Results 그림과 같은
   높이로 그리며, Compare를 열면 창(pane)이 스크롤되어 그림의 가운데가 보이고 짝지어진 모드 선택은 그 위에
   남습니다. probe 줄(*No point selected.*)은 각 그림 아래에 있고, A와 B의 형상, 파장, 코어 메시를 밝히는
   문장은 그림 뒤에 옵니다. 그 아래 표는 A와 B의 모드를 장 겹침으로 짝짓습니다([모드 짝짓기](#compare의-모드-짝짓기)).
   짝지어진 모드마다 행 하나 *1 ↔ 1*(A mode 1 ↔ B mode 1)에 양쪽 편광, 겹침, A와 B의 n_eff, Δn_eff (B − A),
   A 대비 Δ %, A와 B의 A_eff, 흡수 손실, n_g가 나오고, 표 위 줄에 각 실행(이름, 크기, λ)이 표시됩니다. n_eff는 어디서나(결과, 모드 목록,
   Compare) 소수 8자리입니다.
6. 첫 번째 저장 버튼인 **Save**(**File › Save**, Ctrl+S)는 탭의 모든 모델과 보관 결과·보기 설정을
   [프로젝트 파일](#프로젝트-파일)로 저장합니다. 이 모델만은 **File › Export › Model with runs (session
   file)…**이 세션 파일로 씁니다. 파일 이름은 응용과 현지 날짜·시각으로 정해지며(예:
   `optical-waveguide-session-2026-11-21-1305.json`) 브라우저 다운로드로 넘어가거나(Studio의 이름
   대화상자에서 이름을 바꿀 수 있음), 브라우저에 저장 대화상자가 있으면 거기서 고른 파일에 씁니다
   ([Save As가 저장하는 곳](#file-메뉴와-파일-종류)). Studio는 다운로드를 브라우저에 넘길 뿐 실제로
   보관됐는지 알 수 없으므로(다운로드는 취소될 수 있음) Messages에 *Session file … sent to your
   browser's Downloads*가 나오고, 저장 대화상자로 쓰기를 마치면 *Saved to …*가 나옵니다. 현재 입력의 실행이
   없으면 알림이 그렇다고 말합니다: *Current inputs (650 × 300 nm) have no run yet.*
   프로젝트나 세션 파일을 열거나 이 브라우저에서 복원하면 파일이나 기록이 담은 입력이 현재 입력이 되며, 그것은
   흔히 첫 실행이 아니라 마지막으로 저장된 실행의 입력입니다. 33차(M1)부터 그런 열기나 복원의 Messages 줄(프로젝트에서는
   광학 모델 부분)은 그 입력을 밝히는 문장 하나로 끝납니다: 실행의 입력과 같으면 *Current inputs are Run 2 · Design B's.*
   (그런 실행 중 가장 새것으로, *has the results of the current inputs*와 같은 비교; 이름 없는 실행이면 *Current inputs are
   Run 3's.*), 아니면 *Current inputs (650 × 300 nm) have no run yet.*입니다. 모델에 실행이 없으면 아무것도 붙지 않습니다.
   가열 모델의 메시지는 바뀌지 않습니다. 34차(M2)부터 모델을 둘 이상 밝히는 줄(프로젝트 열기 줄과 두 모델 복원 줄)은
   그 문장을 그 줄이 쓰는 광학 모델 제목으로 시작합니다: *Optical waveguide: current inputs are Run 2 · Design B's.*,
   *Optical waveguide: current inputs are Run 3's.* 또는 *Optical waveguide: current inputs (650 × 300 nm) have no run
   yet.* 모델 하나를 밝히는 줄은 *Current inputs are Run 2 · Design B's.*를 그대로 씁니다. 저장 표시는
   헤더에 하나만 있고 하단(footer)은 같은 문구를 그대로 보여 줍니다. 현재 파일 이름과 상태가 나오며,
   다음 편집이나 실행 전까지 *design-a.json · downloaded 03:42*(저장 대화상자로 쓴 뒤에는
   *design-a.json · saved 03:42*), 그 뒤에는 *design-a.json · changed since downloaded*(저장 대화상자로 쓴
   뒤에는 *· changed since saved*, **File › Open…** 뒤에는 *· changed since opened*, 복원 뒤에는 *· changed
   since restored*)입니다. 내려받은 뒤에는 헤더와 하단에 *Your browser may have added “ (1)” to the file
   name.*이라는 title 텍스트가 붙고, Save As 이름 대화상자는 *Later saves download again under this name;
   your browser may add “ (1)”.*이라고 알려 줍니다. 다음 **Save**는 묻지 않고 같은 이름으로 내려받습니다. **File › Export › Model file…**은 결과 없이
   모델만 저장합니다. 완료한 실행이 세션 파일에 없으면 *Not saved to a file · kept for recovery in
   this browser*(기록 중에는 *· updating browser recovery*, 쓸 수 없으면 *· browser recovery
   unavailable*), 세션 파일 저장 뒤 바뀌었으면 *design-a.json · changed since downloaded · kept for
   recovery in this browser*가 표시됩니다. **File › Open…** 뒤에는 헤더에 파일 이름과 함께 *Opened …*가, 복구
   뒤에는 *Recovered from this browser*가 나옵니다. 브라우저 복구는 노트북을 마지막으로 보낸 세션 파일이나
   연 세션 파일과, 노트북이 그 파일과 아직 같았는지를 함께 보관하므로 복구한 세션은 그 파일을 밝힙니다:
   같았으면 *Recovered from this browser · same as file …json*, 바뀌었으면 *Recovered from this browser
   (last sent to a file: … at 13:05; changed since)* 또는 *(opened from …json; changed since)*, 저장하거나 연
   파일이 없으면 *· not saved to a file*. 그 파일과 아직 같았던 복원은 그 파일을 현재 파일로 삼으므로
   **Save**는 바로 그 이름으로 내려받고 **Save As**는 그 이름을 제안합니다. 이 제목과 저장 뒤의 *… · downloaded …*(또는 *· saved …*)는 모델이나 실행이 바뀌거나(입력 편집, 실행 추가, 이름 바꾸기, 고정이나 해제) 다른 파일을 열
   때까지 유지됩니다. 탭 클릭(**Library**, **Model**, **Connections**, **Results**, **Compare**), 고른 실행,
   Compare 선택, 장 보기는 변경이 아닙니다. 변경 뒤에는 제목이 무엇이 바뀌었는지 말합니다: 입력 편집이면
   *design-a.json · changed since downloaded*(모델에 현재 파일이 없으면 *Unsaved inputs*), 실행이면
   *design-a.json · changed since downloaded · kept for recovery in this browser*. 헤더에는 revision 번호가 없습니다. Width를 홀수 nm만큼 바꾸면 Left x가
   0.5 nm 단위가 됩니다. 중심은 정확히 유지되고 Messages가 Left x가 옮겨진 곳을 알려 주며(*Width set
   to 600 nm. Left x moved to −300 nm to keep the centre.*), 입력한 값은 드래그 간격에 맞춰지지 않습니다(크기
   입력란 아래 **More about width and height**). 로컬 복구를 사용하려면 *kept for recovery in this
   browser*를 확인합니다(마지막 갱신 시각은 **Workspace tools**에 나옴). 새로고침하거나 Studio를 다시
   켜면 시작 화면에 **Continue where you left off**가 나옵니다: 작업 하나(프로젝트 파일 하나, 또는 파일이 없는 한 모델의
   기록)마다 돌아가는 길이 하나입니다. 안내 문구는 *Restore brings back completed runs kept in this browser, without
   recomputing.*입니다(30차까지는 Open file…을 둘째 길로 덧붙였음). 상자는 Studio가 이 브라우저에 보관된 기록을 모두 읽은 뒤에
   나타나므로 처음 보이는 제안이 최종입니다. 그 전까지 Library는 상자 없이 Open file…과 카드를 보여 줍니다(전에는 가장 새 버튼이
   잠깐 프로젝트의 한 모델만 복원하다가 두 모델을 제안할 수 있었습니다). 첫째이자 가장 눈에 띄는(채워진) 버튼은 모델과
   상관없이 실행이 있는 가장 새 세션(round 19)이거나, 아래에 적은 프로젝트의 두 모델입니다: *Restore newest from this
   browser: Optical waveguide · 6 runs · Run 1, …*. 그 아래 줄은 이 브라우저 사본이 기록이 가리키는 파일과 어떤지 밝힙니다:
   *Kept in this browser 11:40 AM · not saved to a file*, *… · same as heater-study.json, saved 11:12 AM*(여기서 연 파일은 저장 시각이 없으므로 *same as heater-study.json as opened*), *… · newer than
   heater-study.json, saved here 11:12 AM*(또는 *as opened*), 기록이 밝히지 않으면 *… · last linked to heater-study.json*.
   *Kept in this browser*는 브라우저 사본의 시각이고 *saved*는 언제나 파일을 저장한 시각입니다. *Newer than*은 이 브라우저가
   마지막으로 저장하거나 연 파일과 비교합니다: 다른 컴퓨터나 다른 브라우저 프로필에서 그 파일을 나중에 저장한 것은 여기서
   알 수 없습니다(기록은 파일의 해시나 시각을 따로 보관하지 않음). 프로젝트의 다른 모델의 가장 새 기록이 따로이고(쌍이 아님)
   그 실행이 탭에 없으면 둘째 버튼이 그것을 제안합니다: *Restore from this browser: Heated silicon waveguide · 1 run · Run 1*,
   그 아래 *Older · kept in this browser …*. 나머지 저장된 세션은 모두 닫힌 **Earlier copies in this browser (N)** 아래에
   접혀 있습니다: *Restore Optical waveguide · 2 runs · Run 1, Run 2*, 그 아래 *Older copy · kept in this browser 11:12 AM ·
   matched heater-study.json as saved 11:12 AM*(또는 *matched … as opened*, *not saved to a file*, 그 파일 이후로 바뀌었거나
   밝히지 않는 기록은 *last linked to …*: 오래된 사본은 나중의 저장으로 틀릴 수 있는 *same as*나 *newer than*을 쓰지
   않습니다). **Not now (choose a model below)**는 상자를 제목만 남기고 닫으며, 제목을 열면 같은 버튼이 다시 보입니다. 탭이
   광 실행을 가지는 동안 상자는 숨겨집니다. (round 30까지는 세션마다 자기 버튼이 있었고 버튼마다 *· saved …*(round 29 L2부터 *· kept …*)와 *· older*가
   붙었으며, 모델 카드마다 그 모델의 가장 새 기록을 되풀이했습니다.) 복원 뒤에는 복원한 기록이 목록에서 빠지고 나머지는 새로고침
   없이 Workspace tools(*Restore earlier session from this browser · …*)에 남습니다. **Open file…**은 제안 상자와 카드가 무엇을 제안하든 Library 맨 위 한 곳(그 줄 오른쪽에 프로젝트 이름)에 고정되어
   있고, 옆에 안내 문구는 없습니다(round 32까지는 *A project file is the copy that moves between computers;
   browser recovery stays in this browser.*라는 줄이 있었습니다). 이 버튼은 **File › Open…**과 같습니다. Library 페이지는 브라우저 복구를 한 문구 *Restore
   from this browser*로 부릅니다. 복구는 기록을 쓸 때 보이던 페이지(Model, Results, Compare)를
   그때 고른 실행과 함께 엽니다. Studio가 페이지를 보관하기 전에 쓴 기록과, 페이지를 담지 않는 세션 파일을 열
   때는 실행이 둘 이상이면 Compare, 아니면 Results를 엽니다.
   기본 입력이고 결과가 없는 작업 공간에서는 열기와 복구가 확인 없이 진행됩니다. 그 밖에는
   **Open saved session?**(또는 **Recover saved session?**) 창이 돌아올 실행(이름과 고정
   포함)과 비교, 바뀌는 것, 실제로 있는 물리만 보여 줍니다. 모델을 고르기 전에는 헤더에
   *No model chosen*, 상태 표시줄에 *Choose a model to start*가 나오고 Study sequence에는
   단계가 없습니다. 방금 고른 모델은 첫 편집 전까지 *New model · not saved*, 그 뒤에는
   *Unsaved inputs*로 표시됩니다. 시작 화면은 모델을 고르면 무엇이 일어나는지 밝힙니다: 모델이
   풀 물리를 정하고, 입력한 치수와 완료한 실행은 그대로 두며, 광학·정상 열·줄 가열 모델 사이에서는
   Undo로 되돌릴 수 있습니다. 가열 실리콘 도파로는 자기 편집용 Undo를 따로 가지며, 다른 모델을
   고르면 빠져나옵니다. 모델마다 Save session이 무엇을 남기는지 적혀 있습니다: 광학 모델은 입력과
   실행, 정상 열과 줄 가열은 입력(결과는 탭에만 남음), 가열 실리콘 도파로는 모델과 그 실행입니다.
   광학 실행이 있는 채로 가열 모델을 열면 Messages가 한 줄로 *Optical waveguide runs stay in this tab ·
   Library › Optical waveguide returns to them*이라고 알립니다. 그 뒤의 **More**는 이 탭이 닫거나
   새로고침할 때까지 그 실행을 가진다는 것과, 그 뒤에 무엇이 그 실행을 가지는지를 밝힙니다:
   **Library › Continue where you left off › Restore**(최신 세션 네 개를 보관하는 브라우저 복구), 그 실행을 가진
   세션 파일로 **Open session**, 또는 아무것도 없음. 탭에 한 모델의 실행이 없고 브라우저 복구에 그 모델의 세션이 있으면(예:
   다시 켠 뒤) 그 모델의 카드가 컨트롤이 아닌 한 줄로 밝힙니다: *Kept in this browser · 2 runs · Restore at the top of the
   page*. 복원 자체는 위 상자에 있습니다. 카드를 고르면 그 실행 없이 모델이 열리고 기록은 계속 나열됩니다. (round 30까지는
   카드에 자기 *Restore from this browser · …* 버튼과 **Start new (no runs)**가 있어 상자를 되풀이했습니다.) 카드마다 끝에 **Open model**이 있습니다. 이미 프로젝트에 있는 모델의 카드는 보이든 아니든 대신
   **Return to Optical waveguide (2 runs)**로 끝나며(round 18; *Open model*이 모델을 초기화할 것처럼 읽혔음), 실행이 없는 모델은
   **Return to Optical waveguide**입니다. round 20부터 문구가 모델 이름을 담으므로(*Return to Heated silicon waveguide (1 run)*)
   두 카드가 같게 읽히지 않습니다. 다른 모델이 보일 때 누르면 모델이 study 설정까지 떠날 때 그대로 나옵니다.
   광학 모델 자신의 라이브러리에서 누르면 study 설정만 처음 값으로 돌아가고 형상, 파장, 실행은 남습니다. 바꾼 설정이 있으면 카드가
   *Open Optical waveguide with default study settings (2 runs kept)*로 읽히고, 메시지가 Undo로 되돌릴 수 있다고 말합니다. 설명 끝에 *Runs stay in this tab when you switch models; this browser can bring completed runs back after you close it.*이 있습니다(round 28, G4; 그 전에는 브라우저 복구와 어긋나는 *Runs stay in this tab until you close it.*):
   모델을 골라도 이 탭의 실행은 남고, 복원 제안은 브라우저의 실행을 되살립니다. 실행이 있는 탭의 모델을 열면 떠날
   때의 페이지와 상관없이 그 Results로 갑니다(round 17; round 16은 Compare로도 돌아갔습니다): 광학 모델은 마지막으로 본 실행과
   함께, 가열 모델은 마지막 결과 페이지와 함께. 실행이 없는 모델은 Model로 엽니다. 페이지는 맨 위에서 시작합니다. 프로젝트의 다른 모델이 이 탭에 있으면 가장 새 버튼 아래 줄이
   *· Heated silicon waveguide · Run 1, Run 2 already in this tab*으로 끝나 탭이 가진 실행을 밝힙니다. 복구 항목은 모두 모델,
   실행 수, 실행(*Run N*, 이름이 있으면 이름과 함께)을 보여 줍니다. 예: *Optical waveguide · 2 runs · Run 1 · design A, Run 2*.
   Workspace tools 목록(*Restore earlier session from this browser · …*)은 기록이 연 세션 파일이나 마지막으로 보낸 세션
   파일도 밝힙니다: 기록이 그 파일과 아직 같았으면 *· same as file …json*, 아니면 *· file …json, changed since*, Studio가
   그것을 보관하기 전에 쓴 기록이면 *· file …json*. round 18부터는 브라우저 복구가 같은 프로젝트 파일에 다른 모델의 기록도
   가지고 있으면 그 모델도 밝힙니다: *· also in this project: Heated silicon waveguide · Run 1*, 탭이 그 모델의 실행을
   가지고 있으면 *· … (already in this tab)*(round 30까지는 *(restored separately)*를 붙였음).
   round 20부터 탭이 두 모델 어느
   쪽의 실행도 가지고 있지 않으면 카드 위 상자의 가장 새 제안이 프로젝트의 두 모델을 다 복원합니다: *Restore newest from this
   browser: Optical waveguide (6 runs) and Heated silicon waveguide (2 runs)*. 그 줄은 두 기록이 모두 파일과 같을 때만
   *same as*, 아니면 *newer than*이라고 하며, 두 기록 중 더 새 시각을 씁니다.
   가장 새 기록을 그 버튼처럼 복원하고, 그 복원이 끝나면(불러오기 질문에 Replace로 답한 뒤; Cancel은 둘 다 멈춤) 모델,
   시각, 파일로 다시 찾은 다른 모델의 기록을 복원한 다음 가장 새 기록의 모델을 Results에 보입니다. Messages는 *Restored
   Optical waveguide (6 runs) and Heated silicon waveguide (2 runs) from this browser, not recomputed.*입니다(round 19~21이
   붙이던 번호 문장은 [버전 12](#광학-세션-파일버전-12)부터 없음). 프로젝트 이름과 파일은 각 기록이
   가진 대로 돌아오며(두 기록의 프로젝트 이름이 다르면 더 새 기록의 이름), 두 기록이 모두 같은 프로젝트 파일과 아직 같았으면 헤더가 *… · saved …*로 읽힙니다. 두 번째 복원이 실패하면
   첫 번째는 남고, Messages가 복원하지 못한 모델을 밝히며(*Heated silicon waveguide was not restored: …*) 그 모델의 기록은
   계속 제안됩니다. 두 복원 사이(서버가 두 번째 모델의 기록을 읽어 확인하고, 그 질문에 답할 때까지)에는 프로젝트 저장이
   기다립니다: *Project not saved: both models are still being restored from this browser; save once they are both back.
   Nothing was written.* 전에는 그때 저장하면 기억한 파일 이름으로 첫 번째 모델만 든 프로젝트를 쓰고 다른 모델은 말하지
   않았습니다. 탭이 한 모델의 실행을 가지고 있으면 제안은 전처럼 자기 모델만 복원하고 그 줄이 다른 모델을 *already in
   this tab*으로 밝힙니다. round 21부터 가장 새 제안이 둘 다 복원하는 동안 상자는 다른 모델 자신의 기록을 다시 나열하지 않고(이제
   둘째 버튼으로도, 오래된 사본으로도), 오래된 항목은 다른 모델을 뺍니다: 그것은
   다른 모델의 가장 새 기록을 가리켜, 오래된 항목이 저장된 뒤에 만든 실행을 밝힐 수 있었습니다. 이 브라우저에서의 모든 복원은 먼저 이 탭의
   대기 중인 복구 저장을 씁니다(0.7초 타이머를 기다리지 않고 바로). 그래서 이어 가는 기록이 저장된 기록입니다: 전에는 한 쌍의
   두 번째 복원이 서버가 모델을 확인하는 동안 이 탭이 바꾼 기록을 이어 갈 수 있었고, 그러면 이후의 모든 저장이 다른 탭의 변경으로
   읽혀(*browser recovery changed in another tab*) 자동 복구가 멈췄습니다. 다른 탭이 한 변경은 전처럼 감지합니다.
   저장된 세션은 최신순으로 한 번씩만 나옵니다. 입력(또는 모델)과 실행이 같은 기록은
   보기(페이지, 장 보기), 고른 실행, Compare 선택, 실행의 출처(여기서 계산, 파일에서 엶, 복구), 파일
   연결이나 저장 시각이 달라도 한 세션입니다. 가장 새 기록을 보여 주고, 합친 기록 중 하나라도 파일을
   가리키면 그 파일 이름을 붙이며, 이 탭에 열려 있는 세션은 제안하지 않습니다. 시작 화면은 한 단어, model을 씁니다: **Library** 탭, *Choose a starting model*,
   *Model library · Choose a model*. 카드의 표시는 돌리는 솔버를 적습니다: *Optical mode solver*, *Heat conduction
   solver*, *Electric current and heat solver*, 가열 실리콘 도파로는 *Heat → optical modes · coupled*. **Run
   study**를 누르기 전에는 아무것도 계산하지 않습니다.

현재 모델을 유지하고 결과만 추가하려면 **Add runs from file (inputs unchanged)**을, 모델과 노트북을
모두 교체하려면 **File › Open…**을 사용합니다. *Result for the current inputs*와 *Current inputs
differ from this run: this run 600 × 300 nm · Silicon, current 700 × 300 nm · Silicon*(다른
부분만: 형상, 파장, 코어 메시)은 Results와 고른 실행의 설정에서 결과의 설계 출처를 나타냅니다. 단계
막대의 Results 단계는 보고 있는 실행을 설명하고(*Result for these inputs* 또는 *Current inputs differ
from this run*), 누르면 그 실행을 보여 줍니다. Results 제목 아래 줄은 각 부분을 한 번만 씁니다: 다른
부분은 두 값을, 나머지는 그 뒤에 씁니다(*…, current 700 × 300 nm · Silicon; unchanged: λ 1550 nm ·
core mesh 30 nm*). round 23(E6)부터 광학 줄은 어느 한쪽이 기본값이 아니면 실행을 비교하는 모든 입력(스터디 서명)을
씁니다: 위치만 다를 때 형상 위치(*at Core (-300, 0) nm*), PML 두께와 열린 가장자리를 포함한 경계(*closed window*, *open
boundary (PML 1 µm) on left, right and bottom*), 탐색(*highest n_eff*, *nearest to n_eff 2.46*, 열린 경계의 *search near
2.46*), *Modes to find 4*, *group index on* 또는 *off*: *this run 600 × 300 nm · Silicon · closed window · highest n_eff ·
Modes to find 2 · group index on, current Core 500 × 220 + Substrate 3000 × 700 nm · Silicon · open boundary (PML 1 µm) on
left, right and bottom · search near 2.46 · Modes to find 4 · group index off; unchanged: λ 1550 nm · core mesh 30 nm*(전에는
경계, 탐색, 바뀌지 않은 n_g가 빠졌음). 기본 스터디의 실행과 입력은 전과 같이 읽힙니다. 정상 열과 줄 가열 결과도 같은 말을 씁니다. 광 Results는
모드 표를 먼저, 그 아래에 표본과 선 프로파일이 있는 장 그림을 보여 줍니다. 설계 사이의 모드는
Compare가 순위가 아니라 장 겹침으로 짝짓고, Results와 Compare의 도크 안내는 *Each result keeps the
inputs it was run with · Compare matches modes by field overlap · convergence not certified*입니다.

## 모델 편집

애플리케이션을 고르고 모델 트리나 그림에서 물체·경계를 선택한 뒤 속성을
편집합니다. 고른 형상의 **Name**과 **Material** 칸은 각자 레이블을 가지므로(`for`) 화면 낭독기와
테스트가 그 낱말만으로 이름을 붙입니다(round 19; 전에는 Material 레이블이 목록을 감싸 고른 값까지 읽었습니다).
광학 애플리케이션은 실제 2D 모드 계산을 실행합니다.
Heated silicon waveguide 애플리케이션은 정상 열전도와 광 모드를 결합한 모델 하나로
실행합니다([다중물리 모델](#다중물리-모델-열--광-모드)). 네 인터페이스를 모두 켠 예전 입력 파일은 이전의
개념 미리보기를 열며, 그 결합 그림, 전압, 기계 조건은 아무것도 실행하지 않습니다.

광학 어댑터는 계산창 x = ±1500 nm, y = ±1200 nm 안에 형상 최대 여덟 개를
지원합니다. 사각형, 원, 꼭짓점 3–12개의 다각형이며 배경은 실리카입니다. 형상 재료는
실리콘, 실리콘 질화물, 실리카, 공기, 사파이어, 니오브산리튬, 인화인듐, 비소화갈륨,
플루오린화칼슘, 플루오린화마그네슘 중에서 고르며 모두 1400–1700 nm에서 무손실 physmat
데이터를 사용합니다. 사파이어·니오브산리튬·플루오린화마그네슘은 단축 결정이지만 상광선
굴절률을 등방성 재료로 사용하므로 복굴절과 결정 방향은 다루지 않습니다. 빛을 가두려면
실리카보다 굴절률이 높은 재료(실리콘, 실리콘 질화물, 사파이어, 니오브산리튬, InP, GaAs)의
형상이 하나 이상 있어야 합니다. 형상은 목록 순서대로 그리며 simcase 형상
계약과 같이 **겹치는 곳에서는 나중 형상이 우선**합니다. 립 도파관은 슬랩을 먼저,
리지를 나중에 둡니다. 사각형과 다각형은 꼭짓점 좌표로 제출하므로 nm 단위로 맞닿은
형상은 솔버 문서에서도 정확히 같은 경계를 공유합니다. 파장(1400–1700 nm)은
**Optical modes**, 코어 메시 크기(20–60 nm)는 **Mesh**에서 정하며 새 모델은 500 × 220 nm
실리콘 코어 하나와 1550 nm, 30 nm로 시작합니다. 코어 메시는 이 고굴절 재료
형상에 적용하고 실리카·공기·CaF2·MgF2 형상은 점진적 배경 메시를 사용합니다. 계산창
[-1.5, 1.5, -1.2, 1.2] µm와 PEC 경계는 고정됩니다. **Modes to find**(**Optical modes**와
**Study**에 있음, 1–8의 정수, 기본값 2)는 실행이 요청하는 모드 수를 정합니다. 엔진은 n = 1.45보다
위(Re n_eff)인 모드를 Re n_eff 순서로 남깁니다. 도파 모드가 그보다 적으면 Results가 모드 표 위에
*Found 3 of 8 modes above n = 1.45*라고 알리고, 표에는 그만큼의 행만 있습니다. 결과마다 사용한
형상·파장·코어 메시를 표시하고 요청한 모드 수를 함께 보존합니다.

Modes to find는 모델과 함께 저장됩니다. 모델 파일, 브라우저 초안, 브라우저 복구, 세션의 입력이
이 값을 보존하고([버전 8](#입력-파일의-study-설정버전-8)), 세션의 실행마다 요청한 모드 수도 보존합니다.
이 값의 변경은 입력 편집이므로 **Undo**와 **Redo**가 다루며, 저장할 때까지 제목은 *Unsaved inputs*입니다.
입력 파일을 열면 파일의 값으로 설정되며 버전 6·7 파일이면 2입니다(이전 Studio는 값을 바꾸지 않았음). 세션을
열면 세션의 입력이 버전 8일 때는 그 입력의 값으로, 아니면 이전처럼 선택한 실행의 값으로 설정됩니다. 그래서
모드 4개 실행을 고른 채 모드 2로 저장한 세션(입력은 버전 7)은 이전 파일처럼 4로 열립니다. 새 모델은 2로 시작합니다. 모드 2개일 때 솔버 문서는 이전 Studio가
보낸 문서와 바이트 단위로 같으므로 n_eff, TE 비율, 유효 면적이 바뀌지 않습니다.

**Study**와 **Physics › Optical modes**의 **Also compute group index (3 solves)**(두 곳에 같은 상자 하나,
기본값 꺼짐. 설명은 “Also solves at λ ± 1 nm and takes n_g from the change (about 3× slower). Off: one
solve, no n_g. n_g includes the dispersion of the materials (evaluated at λ ± 1 nm).”이고, 켜거나 끄면 Messages가 다음 실행이 하는 일을 *Group index on: the next run also
solves at λ ± 1 nm and gives n_g (about 3× slower).* 또는 *Group index off: the next run is one solve,
without n_g.*로 알립니다)는 실행 문서에
`results.group_index = {"wavelength_step": "1 nm"}`를 더합니다. 그러면 엔진은 같은 메시를
λ0 − 1 nm와 λ0 + 1 nm에서도 풀고(광학 모델의 재료는 모두 physmat 기록이며 엔진이 푸는 파장마다 값을 구하므로
n_g에 재료 분산이 들어감. **Physics › Optical modes**의 **Material data**가 *physmat materials, evaluated at
each wavelength solved*로 알림), 중앙 차분으로
n_g = n_eff − λ0 dn_eff/dλ0를 돌려줍니다. 실행 시간은 약 세 배입니다([단일 study의 군굴절률](group_index.md)).
꺼져 있으면 문서는 이전과 같은 `optical-shapes-v8` 문서이며 바이트 단위로 같습니다. 켜면 달라지는 것은
`results.group_index`뿐이고, λ0의 n_eff와 장은 같은 값입니다. 이 상자는 Modes to find처럼 모델과 함께
저장되며 **Undo**와 **Redo**가 다룹니다. 새 모델은 꺼진 상태로 시작합니다. 입력 파일을 열면 파일의 값으로
설정됩니다(버전 6·7이면 꺼짐). 세션을 열면 세션의 입력이 버전 8일 때는 그 입력의 값으로, 아니면 선택한
실행의 값으로 설정됩니다. **Use this run's inputs**를 누르면 실행에 맞춰 설정됩니다(n_g가 있는 실행이면 켜짐). 이 상자는 실행과
비교하는 study의 일부입니다. 상자를 켜면 n_g가 없는 실행은 현재 입력의 실행이 아니고, 상자를 끈 채 한
문서 검사는 이전 입력의 검사입니다. 어댑터는 `optical-shapes-v8` 그대로이고 실행의 `settings`도 바뀌지
않습니다. 실행 표 CSV는 n_g를 `group_index [1]` 열에 씁니다.

n_g가 있는 실행은 그 값을 버전 9 칸 `group_index`와 `group_index_method`에 보관합니다. 그 문서는 다른
실행처럼 settings에서 다시 만들고, `results.group_index`를 더합니다. 그 `wavelength_step`은
`group_index_method`에 적힌 간격입니다.

재료 굴절률은 선택한 파장에서 계산하며, 하한은 실리콘 데이터 범위 안에 있습니다.
코어 메시를 거칠게 하면 계산이 빠르고 세션 파일이 작아지지만 n_eff가 달라집니다.
1400 nm에서 500 × 220 nm 실리콘 코어는 20 nm와 60 nm 메시 사이에 약 0.01 차이가 납니다.
설계는 같은 메시 크기에서 비교하고, 차이가 수치적으로 분해되는지는 메시를 줄여 확인하세요.
고정 계산창과 PEC 경계의 영향은 긴 파장과 작은 코어에서 커집니다. 이 설정은 메시나
계산창 수렴을 인증하지 않습니다. 넓은 실리콘·실리콘 질화물 영역을 촘촘한 코어 메시로
계산하면 오래 걸리고 결과도 커집니다. Linux 점검에서 계산창을 채운 실리콘 블록은 20 nm에서
약 22초, 결과 14 MB였으므로 이런 실행이 여러 개면 세션이 16 MiB를 넘을 수 있습니다.
이때는 실행을 하나씩 내보내세요(**Export this run**). 다른 지원 광학 해석은 기존 편집기를
사용하세요. 작업공간이 엔진의 모든 API를 노출하지는 않습니다.

잘못된 숫자 입력은 화면을 옮겨도 유지됩니다. 저장·열기·실행 전에 수정하거나
버려야 합니다. 실행 취소·다시 실행은 최대 60회 편집을 유지하며, 결과의 입력
복원도 새 편집으로 기록합니다. 넓은 화면에서는 패널 폭을 조절할 수 있으며
브라우저에 저장됩니다. 입력 revision은 이 탭의 편집 횟수일 뿐이며 헤더에 표시하지 않고 Git
커밋도 아닙니다.

모델 그림에서 확대·축소, 이동, 전체 맞춤을 사용할 수 있습니다. 그림에 포커스를
두고 +/−, 방향키, Home으로도 조작합니다. 확대는 100–400%이며 각 뷰의 카메라는
탭에서 화면을 이동해도 유지됩니다. 개념 미리보기는 개념도입니다. 광학전용 뷰는 x/y 동일 축척과 nm 치수를 갖는
2D 단면이며 실행 문서와 같은 형상으로 그립니다. 실리카 계산창 x = ±1500 nm,
y = ±1200 nm 위에 모든 형상을 그리는 순서대로 표시합니다. 처음에는 계산창에 맞춰 열리며
**Fit view**로 돌아가고 **Fit shapes**로 현재 설계를 확대합니다. 옅은 격자는 100 nm마다,
진한 선은 500 nm마다 표시하며 위치를 읽기 위한 표시일 뿐입니다. Boundaries에서 고정된 네
PEC 경계를 확인할 수 있으며 열·기계 경계조건으로 지정하지 않습니다. CAD 편집기는
아닙니다. 카메라 변경은 입력·편집 이력·저장 파일·계산 결과를 바꾸지 않습니다.

광학 Geometry 속성 패널은 형상을 그리는 순서대로 나열합니다. 형상을 추가·복제·삭제하고
앞/뒤 순서를 바꾸며 이름과 재료를 정합니다. 사각형은 왼쪽 x·아래 y·폭·높이, 원은
중심·반지름, 다각형은 한 줄에 꼭짓점 하나씩 `x, y`로 편집합니다(필드를 벗어날 때
적용하며 변이 교차하거나 닿으면 안 됩니다). 계산창 밖이나 10 nm 미만 값은 잘못된
초안으로 남아 저장·실행을 막고, 고치거나 되돌리기 전에는 다른 형상을 선택할 수 없습니다.

**Align**은 선택한 형상의 외곽이 정확히 맞닿도록 옮깁니다. x = 0 가운데 맞춤, y = 0 위에
놓기, 기준 형상의 왼쪽·오른쪽·위·아래에 붙이기, 기준 형상 가운데 맞춤을 지원하며 맞닿은
변은 실행 문서에서도 같은 좌표가 됩니다. 계산창을 벗어나는 정렬은 거부하고 형상을
유지합니다. **Drag step**(1, 5, 10, 50 nm)은 드래그 이동 간격과 변·꼭짓점이 맞춰지는 격자를
정하며 모델이 아닌 화면 설정입니다.

Bodies를 선택한 상태에서 그림의 형상을 누르면 선택합니다. 선택한 형상을 드래그하면
이동하고, 노란 핸들을 드래그하면 사각형 한 변·원 반지름·다각형 꼭짓점을 옮기며
놓을 때 적용합니다. 드래그는 Drag step(기본 5 nm)을 따르고, 형상이나 핸들에 포커스를 두면
방향키로 10 nm(Shift: 1 nm)씩 옮깁니다. 미리보기는 놓기 전까지 모델을 바꾸지 않으며
Escape·포인터 취소·창 크기 변경·포커스 상실·페이지 숨김은 미리보기를 버립니다.
이동은 계산창 안으로 제한하고 완료한 조작 하나가 되돌리기 하나입니다. 조작 시작 시의
화면 좌표 변환을 사용하므로 확대·이동 상태에서도 단위 변환이 같습니다.

## 정상 열전도 판

**Library → Steady heat conduction**을 고르면 JSON 없이 정상 열전도 문제를 편집합니다.
판은 왼쪽 아래 모서리가 (0, 0)인 균질 직사각형 하나이며 크기는 mm, 열전도도 k [W/(m·K)]와
균일 열원 Q [W/m³]는 상수입니다. 그림에서 변을 선택하거나 **Heat transfer**를 열어 변마다
조건 하나를 줍니다. 단열(열유속 0), 고정 온도 [K], 안쪽 방향 열유속 [W/m²](양수는 판 안으로
들어옴, 문서의 `inward_heat_flux`), h [W/(m²·K)]와 주위 온도 [K]의 대류 중에서 고릅니다. **Mesh**는 x·y 방향 구조 분할 수를
정하고 노드·삼각형 수를 이 서버의 한도와 함께 보여 줍니다.

온도 수준이 정해지고(어느 변에 고정 온도나 h > 0인 대류), 이웃한 고정 온도 변이 모서리에서
같고, 메시가 서버 한도 안이면 실행할 수 있으며 그렇지 않으면 이유를 표시합니다. 잘못된 값은
강조된 초안으로 남아 고치거나 되돌리기 전까지 실행·저장을 막습니다. **Run study**는
`thermal.steady2d` 문서(정확한 JSON은 **Study**에서 확인)를 만들고 고전 Studio 페이지와 같은
공개 열 경로로 검증한 뒤 계산합니다. 결과는 실제 결과 메시 위에 온도(P1, 삼각형 안에서 보간)
또는 열유속 |q|·qx·qy(삼각형마다 상수)를 열유속 화살표와 함께 보여 주며, 최저·최고 온도와
클릭한 지점의 값을 표시합니다. 결과는 계산할 때의 입력을 유지하고, 편집 후에는 이전 입력으로
표시되며 **Restore run inputs**로 그 입력을 되돌릴 수 있습니다.

열 입력은 입력 파일·초안·브라우저 입력 복구·실행 취소 기록에 저장됩니다(프로젝트 버전 7,
판 길이 mm, 열유속 변은 안쪽 방향 열유속). 열 결과는 탭 안에만 남고 세션·실행 기록·비교·브라우저 노트북 복구는 광학 전용입니다.
과도 열전도, 영역별·온도 의존 재료, 임의 형상은 이 애플리케이션에 없으며(Joule 가열의 영역별 재료는
[Joule 가열 애플리케이션](#이름-붙은-영역의-joule-가열)), 고전 페이지의 JSON
인터페이스가 계속 제공합니다.

## 이름 붙은 영역의 Joule 가열

**Library → Joule heating**을 고르면 JSON 없이 이름 붙은 재료 영역의 정상 Joule 가열을
설정합니다. 계산 영역은 왼쪽 아래 모서리가 (0, 0)인 mm 단위 직사각형과 바탕 재료입니다.
**Geometry**에서 사각형·원·다각형을 최대 여덟 개 더하며(겹치는 곳은 나중 형상이 이김), 각
형상은 재료 하나의 이름 붙은 영역입니다. **Materials**에는 이름 붙은 재료를 최대 여섯 개 두고,
재료마다 열전도율 k [W/(m·K)]와 전기전도율을 줍니다. 전기전도율은 상수 σ [S/m]이거나 기준
전도율·기준 온도·계수 α [1/K]·유효 온도 범위를 가진 선형 저항률 모델
σ(T) = σ₀ / (1 + α (T − T₀))입니다. **Electric currents**에서 변마다 절연, 고정 전위 [V], 안쪽
방향 전류 밀도 [A/m²] 중 하나를, **Heat transfer**에서 단열, 고정 온도 [K], 안쪽 방향 열유속
[W/m²], 대류 중 하나를 고릅니다. **Mesh**는 mm 단위 요소 크기입니다. 사용하는 재료에 모델이
있으면 해석은 `joule.temperature2d`이고 **Study**에서 반복을 정합니다: 방법(Picard 기본, 또는 Newton),
초기 온도와 문서의 기본값(완화 0.5, 상대 허용오차 1e-10, 반복 100회, Studio 상한 500회), 그리고 양식이
1e-9 K로 시작하는 온도 허용오차입니다. Newton은 완화를 쓰지 않고(칸을 숨기고 값은 보관) Studio 상한인
최대 17걸음입니다. Newton을 고르면 한도를 17 이하로 낮추고, 다시 Picard를 고르면 한도를 100으로
되돌립니다. 상수 재료만 쓰면 `joule.steady2d`입니다. 기본 모델은
[영역 Joule 검사](electric_joule.md#재료-영역-온도-의존-joule-가열)의 두 재료 띠입니다.

어떤 변이 전위를 고정하고, 어떤 변이 온도를 고정하거나 h > 0인 대류를 가지며, 주어진 모든 온도가
모든 모델 재료의 유효 범위 안에 있고, 이웃한 고정 변이 모서리에서 같은 값(전위와 온도)을 가지며, Studio의
작업 자리 하나를 열 작업이 쓰고 있지 않으면(열 작업도 Joule 작업을 같은 방식으로 기다림) Run이 켜지고,
아니면 이유를 보여 줍니다.
**Run study**는 문서(**Study**에 표시)를 만들어 Studio의
[Joule route](electric_joule.md#studio-영역-문서)에서 그 영역·메시 한도로 검증하고 실행합니다. 거부(예:
한 모서리의 두 전위, 절점 상한을 넘는 메시, 수렴하지 않는 반복)는 그 문장으로 보여 줍니다.
결과는 Graphics의 실제 메시와 영역 경계 위에 온도와 전위(P1) 또는 전류 밀도 |J|, Joule 전력 밀도,
열유속 |q|(삼각형마다, 화살표 선택)를 그리고, Settings에 수지(공급 전력, Joule 전력, 바깥으로
나가는 열, 온도 범위, 고정 변마다 흐르는 전류, 깊이 1 m당)를, 클릭한 지점의 값을 보여 줍니다.
하단 영역의 **Solver log** 줄은 방법과 횟수("Picard 31 iterations", "Newton 3 steps"), 마지막 온도·전도율
변화, 세 전력 수지를 보여 주고, 펼치면 Picard 반복 또는 받아들인 Newton 걸음마다 |ΔT|, Δσ/σ, 최고 온도를
나열합니다. 재료가 모두 상수이면 한 번에 풀었다고
표시합니다. 결과는 입력을
유지하며 **Restore run inputs**로 되돌립니다. Joule 입력은 입력 파일·세션·초안·복구·실행 취소
기록에 저장되고(버전 7. 반복 방법은 선택 키로, 없으면 Picard이므로 이전의 버전 7 파일은 그대로 읽힙니다.
방법이 추가되기 전의 Studio는 Newton 파일을 경고 없이 Picard로 엽니다), Joule 결과는 열 결과처럼 탭 안에만 남습니다. 다른 애플리케이션으로 옮긴 뒤 끝난 실행의 결과는
Joule 애플리케이션에서 기다립니다. 실행 취소는 진행 중인 작업을 계속 따라가고, 파일을 열면 그 결과를
버립니다. 다중 물리 미리보기의 인터페이스 상자로는 전류와 열만 남길 수 없습니다. 그 조합은 Joule 가열
애플리케이션입니다. CI는 Linux, macOS, Windows에서 설치한 wheel로 이 애플리케이션을 실제
브라우저로 실행합니다([개발 안내](../../development.md)): 기본 모델의 Picard·Newton 실행, 거부된 Newton
실행의 문장 표시, 상수 재료.

## 2D 자기

**Library → 2D magnetics**를 고릅니다(이전 버전의 이름은 *Transient magnetics*, 과도 자기). 이 페이지는
`/api/magnetics2d/run`으로 다섯 문서 형식을 실행합니다.

- [`em.transient_eddy2d`](em_transient_eddy2d.md): 시간 영역의 평면 또는 축대칭 와전류;
- [`em.eddy_current2d`](em_eddy_current2d.md): 주파수 하나 이상에서의 평면 와전류와 임피던스;
- [`em.induction_heating_axisymmetric`](em_induction_heating_axisymmetric.md): 주파수 하나와 정상 온도;
- [`em.rotating_machine2d`](em_rotating_machine2d.md): 시간에 따라 도는 기계;
- `em.rotating_machine_static2d`: 그 기계의 각도 훑기.

처음에는 구리 막대 둘의 와전류 예제를 엽니다.

- **열기.** **Open example**은 함께 배포되는 문서 일곱을 보여 줍니다: 구리 막대 둘, 판 위의 코일, 무슬롯 4극 기계,
  12슬롯 8극 코깅 훑기, 50 Hz와 2 kHz의 구리 막대 둘, 적층 철심 아래의 모선과 철손, 유도 코일 속의 구리 막대. **Open document**는 문서 파일을, **Open session**은 이 페이지의 세션 파일을 읽습니다.
- **값.** 트리는 종류, 재료, 구동이나 권선, 자석, 자속 벽, 시각(또는 회전자 각도), 회전자 속도를 보여 줍니다. 행을
  누르면 그 설정이 열립니다.
  - 재료마다 μr와 σ;
  - 원천마다 구동(전류, 전기장 또는 전압; 상수 또는 사인)과 저항;
  - 자석의 B_r와 자속 벽의 값;
  - 끝 시각과 단계 수;
  - 회전자 속도: 한 단계에 피치의 정수배만큼 돌아야 하며, 아니면 그렇게 되는 가장 가까운 속도와 함께 거부합니다;
  - 회전자 각도: 각각 피치의 정수배;
  - 주파수 형식: 주파수(`em.eddy_current2d`는 쉼표로 나눠 여럿), 원천마다 전류의 **최댓값**과 위상, 유도 가열에서는 열전도도 k.

  철심의 손실 법칙과 주기, 그리고 두 주파수 형식의 자속 벽·외부장·열 조건은 읽기만 합니다.

  형식 밖의 값은 문서가 바뀌기 전에 이름을 밝힌 말로 거부합니다. 모양(와전류 문서의 사각형, 기계의 층과 섹터)은 이
  페이지가 아니라 문서에서 고칩니다.
- **실행.** Studio는 먼저 메싱합니다. 절점이 50,000개를 넘는 메시나 각도가 401개를 넘는 훑기는 풀기 전에 자기 말로
  거부합니다.
- **장.** 실행은 시계열을 모든 시각에서 남깁니다. 장은 *보존 시각*에서만 남깁니다: 0번부터 m번째마다, 그리고 마지막
  시각이며, m은 실행 기록을 8 MB 안에 두는 가장 작은 수입니다. **Instant** 메뉴는 보존 시각을 나열하고 전체 중 몇 개를
  남겼는지 말합니다. 훑기는 모든 각도를 남깁니다. **Colour by**는 |B|, B_x, B_y(T, 삼각형마다), A(Wb/m, 절점마다),
  J(A/m², 삼각형마다)를 줍니다. 기계의 J는 권선의 턴 · I / 면적이고, 고체 도체의 와전류 밀도는 그리지 않습니다.
  기계의 회전자는 보이는 시각의 각도만큼 돌려 그립니다. 장을 누르면 그 점의 값을 읽습니다.
- **주파수에서의 장.** 메뉴가 주파수를 나열합니다. 그림은 실효값이 아니라 최댓값입니다: |A|, |J|, 그리고 |B|는 한 주기의 최댓값이며 손실 법칙이
  읽는 값입니다. 유도 가열은 줄 손실 밀도(W/m³)와 온도(K)를 더합니다.
- **철손.** [`core_loss` 블록](em_eddy_current2d.md#철손)이 있는 문서는 철손 밀도도 보여 줍니다. 주파수마다 그림 하나, 시간 영역 실행은 마지막
  주기의 그림 하나입니다. **Values**는 전체와 영역별 손실을 주고, 시간 영역에서는 쓴 구간과 양 끝의 차이, 앞 주기와의 차이도 줍니다. 줄 손실에는
  들어 있지 않습니다.
- **시계열과 값.** **Time series**는 다음을 그립니다.
  - 와전류: 원천마다 전류와 구동 값, 손실, 에너지;
  - 기계: 토크, 권선마다 쇄교 자속·전류·전압·유도 전압, 손실, 에너지;
  - 훑기: 각도에 대한 공에너지;
  - 주파수가 둘 이상일 때: 주파수에 대한 깊이당 손실과 도체마다 길이당 저항과 인덕턴스.

  **Values**는 끝 값이나 보이는 주파수의 값을 줍니다. 토크는 Arkkio 띠 공식이며, 기계의
  [칸의 대각선](em_rotating_machine2d.md#칸의-대각선) 때문에 메시 방향 오프셋이 있으면 페이지가 그렇게 말합니다.
- **경고.** [실행의 경고](#실행의-경고)를 장 위에 보여 줍니다.
- **실행과 고침.** 실행 뒤에 문서가 바뀌었으면 결과 위에 알립니다. 다른 문서를 연 뒤에 끝난 실행의 결과는 남기지 않습니다.
- **언어.** `?lang=ko`이면 화면이 한국어로 나옵니다. 읽는 단계의 거부, 문서 속 이름, 그래프 제목, 장 그림 안의 글자는 영어로 남습니다.
- **세션.** **Save session**은 실행을 최대 넷까지 담아 `{format: "openphysics-studio-session", version: 2,
  application: "magnetics2d", document, runs}`를 쓰고, **Open session**은 그것을 다시 읽습니다. 기록의 종류를
  실행하지 않는 Studio는 그 세션을 자기 말로 거부합니다. 이 릴리스에서 이 세션은 프로젝트 파일에 들어가지 않습니다.

검사:
- `tests/simcase/test_studio_magnetics2d.py`: 경로가 `simcase.run`, 경로의 메시에서 푼 것과 같음; 보존 시각;
  numpy와 비교한 장; 예산과 거부.
- `test_studio_magnetics2d_fixtures.py`: 저장한 메시의 기록 고정물 넷.
- `studio_magnetics2d.cjs`: setter, 거부, 트리, 메뉴, 회전자 그리기, 시계열, 세션, 낱말.
- `test_studio_magnetics2d_harmonic.py`, `studio_magnetics2d_harmonic.cjs`: 두 주파수 형식과 철손. 기록이 `simcase.run`과 같고, |B| 그림은 위상 3600개의
  최댓값과 3.8e-7 안에서 같습니다(기준 1e-6).
- `tools/studio_browser/magnetics2d_browser.mjs`: 로컬 브라우저 검사.

## 판과 셸

**Library → Plates and shells**(판과 셸)를 고르면 판과 셸을 풉니다. 이 화면은 아래의 [크게 처지는 셸](#크게-처지는-셸)과,
[판과 쉘](mechanics_shell.md)의 두 정적 문서 형식을 `/api/shell/run`으로 실행합니다: `mechanics.plate2d`(직사각형 안의 등방성 Mindlin 판 또는 플라이 적층)와
`mechanics.shell3d`(직사각형을 평면, 원통, 구에 옮긴 셸). 처음에는 고정된 강판 예제가 열립니다.

- **열기.** **Open example**에는 배포 문서가 있습니다: 고정 강판, [45/−45] 앵글 플라이 판, 크로스 플라이 원통 패널,
  Scordelis–Lo 지붕, 뛰어넘는 지붕. **Open document**는 문서 파일을, **Open session**은 이 화면의 세션 파일을 읽습니다. 종류 행의
  **Save document**는 배포 예제와 같은 모양(두 칸 들여쓴 JSON과 마지막 줄바꿈)으로 문서를 씁니다.
- **고치기.** 트리에는 종류, 직사각형, 격자 칸, 곡면, 단면과 플라이, 플라이 재료, 재료 축, 지지(판: 변마다, 플라이 적층이면
  막 지지까지) 또는 고정 성분(셸: 성분마다 자유, 0, 또는 −0.2 mm나 5 deg 같은 값만큼 움직임), 하중이 있습니다. 행을 누르면 설정이 열립니다:
  - 길이 단위의 직사각형과 칸 수(nx × ny, 삼각형 2 nx ny개);
  - 곡면과 반지름;
  - 등방성 단면(E, ν, 두께) 또는 플라이 적층, 그리고 전단 보정 계수;
  - 플라이 편집기의 각 플라이 재료, 두께, 회전: 위로·아래로, 뒤에 추가, 삭제를 포인터나 키보드로 하고 바뀔 때마다
    알립니다;
  - 플라이 재료마다 등방성 또는 직교 이방성(E1, E2, ν12, G12, G13, G23, 그리고 α1, α2 둘 다 또는 둘 다 없음);
  - 적층 셸의 재료 축;
  - 압력, 셸의 표면력, 플라이 적층의 온도 변화와 기울기, 격자 꼭짓점 (i, j)에 놓는 집중력.

  형식을 벗어난 값은 문서가 바뀌기 전에 이름을 밝혀 거부합니다. 종류 행의 **Units** 메뉴는 한 종류의 값 전부(직사각형의
  길이 단위, E와 G, 두께와 반지름, 압력, 힘, 회전, 온도 기울기)를 다른 단위로 다시 씁니다. 푸는 경우는 같습니다. 고칠
  때마다 검사 경로가 답하고, 거부는 그 경로가 가리키는 칸에 보이며 트리 행에 표시가 붙습니다.
- **실행.** 검사는 삼각형 수와, 한 기계에서 잰 실행으로 어림한 풀이 시간을 주고, 실행 전에 보여 줍니다. 삼각형이
  8,192개(64 × 64칸)를 넘는 격자는 풀기 전에 거부합니다. 실행은 그것을 시작한 문서에 속합니다. 실행 중에 다른 문서를
  열면 그 결과도 거부도 새 문서에 붙지 않고, 실행이 끝날 때까지 실행 단추가 꺼집니다. 실행 뒤에 문서가 바뀌었으면 결과
  위에 알립니다.
- **결과.** 면은 3D 보기에 그립니다(끌어 돌리기, 휠로 확대, 화살표 키, **Top**, **Iso**). **Deformation scale**만큼
  변형해 그리며, 처음 배율은 가장 큰 변위가 크기의 10분의 1이 되도록 고릅니다. **Colour by**에는 처짐 w와 변위, 회전,
  가한 힘과 반력(꼭짓점마다), 그리고 삼각형마다 곡률, 중앙면 변형률(플라이 적층 판), 폭당 막력·모멘트·전단력과 횡전단
  변형률이 있고, **Component**로 성분이나 크기를 고릅니다. 셸의 삼각형 성분은 엔진이 주는 대로 각 면의 좌표계(e1, e2)
  성분이며, 보기에는 보이는 면의 e1을 그립니다. 면을 누르면 가장 가까운 꼭짓점이나 그 삼각형의 값을 읽습니다.
  **Values**에는 엔진, 개수, 변형 에너지, 가장 큰 변위, 반력 합이 있고, 셸에는 변마다 지지가 셸에 주는 힘과 원점 기준 모멘트,
  그 변을 움직인 값이 있습니다(두 변이 함께 고정한 모서리의 몫은 `held`에 먼저 적은 변에 넣습니다). 플라이 적층은 A, B, D, A_s 표를 더합니다. 모든
  수는 유효 숫자 네 자리로 보입니다.
- **두께 방향.** 플라이 편집기 아래 그림은 플라이를 두께 비율대로 회전과 함께 그립니다. 플라이 적층 판이면 누른
  삼각형의 변형률 ε(z) = ε⁰ + z κ도 그리고 플라이 경계마다 적습니다. 셸 결과에는 중앙면 변형률이 없으므로 플라이만
  그립니다. 플라이 응력은 계산하지 않습니다.
- **세션.** **Save session**은 실행 최대 넷과 함께 `{format: "openphysics-studio-session", version: 1, application:
  "plates-shells", document, runs}`를 쓰고, **Open session**이 다시 읽습니다. 이 세션은 이번 릴리스에서 프로젝트
  파일에 들어가지 않습니다. 저장한 실행 안의 문서를 손으로 고쳐도 Studio는 알아채지 못하고, 바뀐 값 옆에 예전 결과를 보여 줍니다.

검사:
- `tests/simcase/test_studio_shell.py`: 저장한 문서와 시험 자체의 편집을 바이트 단위로, 경로와 `simcase.run`을, 보이는
  수·단위 바꾸기·그린 장·면 좌표계를 numpy와, 거부가 보이는 칸, 시간 예산을 비교합니다.
- `test_studio_shell_fixtures.py`: 기록 고정물 다섯.
- `studio_shell.cjs`: 설정자와 그 역, 거부, 트리, 세션, 낱말.
- `studio_shell_page.cjs`: 검사나 실행 중에 다른 문서를 열 때와 실행 뒤에 고칠 때.
- `tools/studio_browser/shell_browser.mjs`: 로컬 브라우저 검사.

### 크게 처지는 셸

이 화면은 [크게 처지는 쉘](shell_large_displacement3d.md)도 실행합니다. 하중이 커지는 동안 셸을 따라가며, 좌굴하거나 뛰어넘는
곳도 지나갑니다.

- **시작.** 배포된 지붕 예제, 이 형식의 문서, 또는 정적 셸에서 시작합니다. 종류 행과, 너무 많이 휜 정적 결과 옆에 있는 **큰 처짐으로
  따라가기**가 문서를 바꾸고 무엇을 바꿨는지 알립니다. **되돌리기**로 전체를 되돌립니다.
- **경로와 초기 결함.** 트리에 행이 둘 더 있습니다. **경로**에서는 호장법으로 전체 하중까지, 걸음과 멈춤을 직접 정한 호장법, 하중 계수
  목록 가운데 고릅니다. **초기 결함**은 평평한 판이 좌굴할 수 있도록 조금 휘어 둡니다.
- **실행 전**에는 상태 하나에 드는 시간과 메모리, 10분에 들어가는 상태 수의 어림을 보여 줍니다. 경로에 필요한 수는 미리 알 수 없습니다.
- **실행 중**에는 마지막으로 푼 상태를 보여 줍니다. **멈추고 남기기**는 풀고 있는 상태까지만 풀고 그때까지의 상태를 남깁니다. **취소**는 바로
  끝내고 아무것도 남기지 않습니다. 10분이 지나면 Studio가 스스로 멈추고 남깁니다. 그때 풀던 상태가 5분 더 걸리면 실행을 끝내며, 남는 것이
  없습니다.
- **어떻게 끝났는지**가 맨 앞에, 그리고 곡선, 면, 표 옆에 있습니다. 끝에 이르지 못한 경로를 완성이라고 부르지 않습니다. 사용자, Studio의
  시간 제한, 걸음 수, 평형이 없는 걸음 가운데 무엇이 끝냈는지 말합니다. 저장한 세션에도 남습니다.
- **곡선**은 한 절점의 변위에 대한 λ, 곧 주어진 하중에 대한 비율입니다. 고정한 변에 값이 있으면 움직인 변의 힘부터 보여 줍니다. 점은 푼
  상태이고 선은 점을 이었을 뿐입니다. 불안정한 걸음은 빨간 파선, 다른 가지로 옮겨 갔을 수 있는 걸음은 점선입니다. 극한점, 분기점, 미는
  힘의 봉우리가 든 걸음은 통째로 표시합니다. 엔진이 그 점의 자리까지 정하지는 않기 때문입니다.
- **슬라이더**는 곡선의 표시, 면, 누른 곳의 값, 표의 상태를 함께 바꿉니다. 면은 실제 처짐 그대로입니다. 색 범위는 끄지 않는 한 모든
  상태에서 같습니다.
- **폭당 힘과 모멘트**는 축이 필요 없는 주값으로 보여 줍니다. 플라이 적층에는 재료 축 방향과 직각 방향의 성분도 있습니다. 아주 긴 경로에서는 일부
  상태에 변위만 남습니다. 그때는 그렇다고 알리고 색을 칠하지 않습니다.

안정한 상태는 하중이 작용하는 동안, 또는 값을 붙들고 있는 동안에만 안정하며, 화면이 어느 쪽인지 말합니다. 하중 계수는 강도가 아닙니다.
재료는 탄성으로 남습니다.

검사: `tests/simcase/test_studio_shell_path.py`는 기록과 화면의 수를 `simcase.run`과 비교하고 경로를 모든 방법으로 끝내 봅니다.
`studio_shell_path.cjs`는 행, 형식 바꾸기와 되돌리기, 끝마다의 말, 모든 부분이 한 상태를 보이는지 검사합니다.

## 매개변수 맞춤 페이지

`/fit`의 매개변수 맞춤 페이지는 Studio의 별도 페이지입니다. `thermal.steady2d` 또는 `mechanics.elasticity2d`
문서의 물리 값과 재료 값을 `simcase.fit`으로 CSV 파일의 행에 맞추고(한 번에 하나, 취소 가능), 오차 막대가 있는
데이터, 모델, 선형화 신뢰대, 곡선 아래의 잔차와 맞춤의 매개변수, 표시, 상관을 보여 줍니다. [Studio의 매개변수
맞춤](studio_fit.md)을 보세요.

## 값을 바꿔 여러 번 푸는 페이지

`/sweep`은 Studio의 별도 페이지입니다. 물리가 이어진 문서를 값 하나를 바꿔 가며 `simcase run`과 똑같이 풀고, 진행, 표, 그림, CSV, 점마다의 파일을
보이며, 결과를 이 컴퓨터에 남깁니다. [Studio에서 값을 바꿔 여러 번 풀기](studio_sweep.md)를 보세요.

## 2D 물리

**Library → 2D physics**(2D 물리)를 고르면 2D 문제를 전용 화면에서 풉니다. 이 화면은 문제 종류 위의 틀입니다. 종류마다
어댑터가 값, 장, 경계 행을 주고, 화면은 그것을 같은 방식으로 그립니다. 이번 릴리스의 어댑터는 `/api/physics2d/run`으로
실행하는 아홉입니다: 정상 유동, 곧 [2D 유동](flow2d.md)의 두 문서 형식 `flow.stokes2d`와 `flow.navier_stokes2d`(평면 또는
축대칭); 시간에 따른 유동 `flow.transient_navier_stokes2d`([아래](#2d-화면의-시간에-따른-유동)); 공액 열전달 `thermal.conjugate2d`([아래](#2d-화면의-공액-열전달)); 다공성 매질 `flow.darcy2d`,
`flow.darcy_transient2d`, `mechanics.poroelasticity2d`([아래](#2d-화면의-다공성-매질)); 반도체
`semiconductor.steady2d`([아래](#2d-화면의-반도체)); 전기화학 `electrochemistry.secondary2d`, `electrochemistry.tertiary2d`
([아래](#2d-화면의-전기화학)); 2D 접촉 `mechanics.contact2d`([아래](#2d-화면의-접촉));
[위상 최적화와 주기 셀](#2d-물리-위상-최적화와-주기-셀)이 하나씩;
[정전 구동](#2d-물리-정전-구동); 화학종 수송 `species.transport2d`([아래](#2d-화면의-화학종-수송)). 이 절은 유동 어댑터로 화면을 설명합니다. 처음에는 기둥이 있는 채널 예제가 열립니다.

- **열기.** **Open example**에는 배포 유동 문서 셋(기둥이 있는 채널, 축대칭 관 입구, Re 100의 덮개 구동 공동)과 끝
  견인력 ±μU/H를 준 평면 쿠에트 유동이 있습니다. **Open document**는 문서 파일을, **Open session**은 이 화면의 세션
  파일을 읽습니다. **Problem types**는 종류를 스토크스와 나비에–스토크스 사이에서 바꿉니다.
- **고치기.** 트리에는 종류, 재료마다 점성 계수(나비에–스토크스면 밀도까지), 경계 이름마다 조건(지정 속도, 견인력, 또는
  둘 다 없음: 응력 없음), 체적력, 요소 크기가 있습니다. 경계 행에서 조건과 두 성분을 정하고, 그 키 안의 순서를 위나
  아래로 옮깁니다. 모양은 문서에서 고칩니다. 형식을 벗어난 값은 문서가 바뀌기 전에 이름을 밝혀 거부하며, 단위는 읽기
  도구가 받는 철자를 씁니다(Pa s; kg/m^3, g/cm^3; m/s, mm/s; Pa, kPa, MPa; N/m^3, kN/m^3; m, mm, cm). 고칠 때마다
  검사 경로가 답하고, 거부는 그 경로가 가리키는 트리 행에 종류의 말 그대로 보입니다. 영역이 r = 0에서 시작하는 축대칭
  성분(관)에서는 왼쪽 변이 대칭축입니다. 메시는 이를 `axis`로 표시하고 성분의 경계 이름이 아니므로, 그 행은 조건 없는
  "대칭축 r = 0"으로 적히고 그 위의 속도나 견인력은 축을 들어 거부합니다.
- **실행.** 검사는 레이놀즈 수 어림값 ρ U L / μ(U는 가장 큰 지정 속력, L은 영역의 가장 짧은 길이), 삼각형 수 어림값
  (4 A / h²), 풀이 시간 어림값을 주며 각각 어림값이라고 적습니다. 이것 때문에 거부하지는 않습니다. 실행은 자식
  프로세스에서 메시를 만들고 풉니다. 실행은 그것을 실행한 문서의 것입니다. 끝나기 전에 다른 문서나 세션을 열면 그
  결과(또는 거부)는 남지 않고, 상태 줄에 "A run of an earlier document finished; its result was not kept"(앞서 연
  문서의 실행이 끝났고 결과는 남기지 않음)라고 적습니다. 앞선 문서에 대한 늦은 검사 답도 같은 식으로 버립니다.
  다른 문서를 열면 그 실행도 취소하고 그렇게 알리므로, **Run**은 서버가 그 실행을 끝내는 대로 새 문서를 풉니다. 옛 문서의
  것인 상태 글(실패의 말)과 시간·바이어스 점 번호도 지웁니다(같은 글을 다시 열면, 곧 그 세션을 저장해 열면 번호는 남습니다).
  경고와 함께 끝난 실행은 그렇게 알립니다. 실행이 시작된 뒤 고친 문서의 실행은 결과를
  남기지만(지난 것으로 표시), 그 거부는 고친 문서의 어느 행에도 표시하지 않고 다음 Run을 막지도 않습니다. 상태 줄은
  그 거부를 고치기 전 글의 것으로 적습니다.
  **Cancel**(취소)은 그 프로세스를 끝내고 결과는 남지 않습니다. 메시를 만든 뒤
  삼각형이 40,000개를 넘으면 풀기 전에 개수와 함께 거부합니다. 메시 생성기 자체의 한도(점 300,000개)에서 멈춘 메싱도
  같이 거부합니다(`mesh.element_size`의 `E-MESH-COUNT`). 그 밖의 실패는 서버 로그를 보라고 하며, 서버 로그에는 그 실행의
  추적 기록이 남습니다. 수렴하지 않는 나비에–스토크스 반복은 엔진의 말(단계 수와
  마지막 잔차)로 거부하며, 그때는 장을 그리지 않습니다.
- **결과.** **Colour by**에는 |u|, 두 속도 성분, 압력(기준과 함께)이 있고, 화면 자체의 보기에 그립니다: 마우스 휠이나
  +와 −로 확대·축소, 끌기나 화살표 키로 이동, **Fit**이나 0으로 맞춤. **Arrows**는 어느 배율에서나 화면에서 간격이 같은
  격자에 속도를 그립니다. 가장 긴 화살표가 간격과 같고 나머지는 |u|에 비례하며, 유체를 벗어나거나 벽이나 기둥을
  가로지를 화살표는 그리지 않습니다. **A click places a streamline seed**(또는 보기에서 Enter, 가운데)로 시작점을 놓으면
  P2 속도를 따라 유선을 적분합니다(4차 룽게–쿠타, 단계는 변 길이 중앙값의 4분의 1). 경계, 3,000단계, 속도가 없는 점에서
  멈춥니다. 그렇지 않으면 클릭은 그 점의 장과 속도를 읽습니다. **Boundaries** 표는 경계 이름마다 바깥 방향 체적
  유량(요약의 값)과 그 경계를 통해 유체가 받는 힘 ∫ (−p n + μ (∇u + ∇uᵀ) n) ds를 변 위에서 줍니다(평면은 깊이당, 축대칭은
  회전 전체의 축 방향 성분). **Balance**는 바깥 방향 유량의 합과 가장 큰 유입에 대한 비이고, **Convergence**는
  나비에–스토크스 실행의 잔차를 로그 축에 그립니다. 모든 수는 유효 숫자 여섯 자리로 보입니다. 범위가 척도(속도 장은 가장
  큰 속력과 하중이 주는 속력 f L² / μ 또는 |t| L / μ 중 큰 값이라 정지한 유체도 해당; 압력은 μ U / L, |f| L, |t| 중
  가장 큰 값)의 1e-12 이하인 장은 쿠에트 유동의 u_y와 p처럼 반올림 오차입니다: 한 색으로 그리고, 색 막대는
  0을 보이며, 메모가 반올림 오차의 크기를 알려 줍니다. 무엇이든 고치면 고친 문서를
  실행할 때까지 결과에 "Run n does not match the model"(실행 n은 모델과 맞지 않습니다)이 붙습니다.
- **Over time.** 시간에 따른 실행은 지도 아래에 이력을 시간에 따라 그리며, 이력마다 제 제목과 단위가 있고(한 종류가 여럿을
  줄 수 있음: 유량, 힘, 로그 축의 잔차) 보이는 순간을 표시합니다. **History**는 모든 순간(기본) 또는 보이는 순간부터
  그립니다. 새 실행이나 문서는 모든 순간으로 돌아갑니다.
  이력은 남긴 순간마다 제 x와 그 x의 제목을 줄 수 있습니다(하중–변위 곡선: 걸음마다의 변위). 그러면 표시와 범위가 그
  x에 놓이고, 축 이름도 그것을 따릅니다.
- **고정 색 범위.** 종류는 장에 제 색 범위를 줄 수 있습니다(액상 분율: 0에서 1). 그러면 지도는 보이는 값과 상관없이
  모든 순간에 그 범위에 걸치며, 지도 아래 주석이 범위가 고정되었다고 적습니다.
- **진행.** 풀이가 걸음을 알리는 종류(적응 걸음을 쓰는 시간에 따른 실행)는 실행 중에 **Cancel** 옆에 끝 시각 중
  도달한 시각, 받아들인 걸음과 버린 걸음, 지금까지의 초를 *t = 40 s / 120 s · 받아들인 걸음 233개(버린 걸음 2개) ·
  12 s*처럼 보입니다. 실행 프로세스는 이를 1초에 많아야 네 번 보내며, 다른 문서를 열어 남겨진 실행은 진행을 보이지
  않습니다.
- **등값선.** 종류는 장 하나, 값 하나, 제목 하나를 줄 수 있습니다(녹는 전선: 액상 분율 0.5). 화면은 보이는 순간의
  장에서 장이 그 값과 같은 선을 삼각형마다 선형으로 계산하고(그 값 이상인 꼭짓점은 위쪽), 지도 위에 흰색 아래 검은색으로
  그리며 지도 아래에 선을 숨기는 확인란과 함께 이름을 적습니다. 장이 모든 곳에서 그 값보다 높거나 낮으면 선을 그리지
  않고 어느 쪽인지 적습니다.
- **세션.** **Save session**은 실행 최대 넷과 함께 `{format: "openphysics-studio-session", version: 1, application:
  "physics2d", document, runs}`를 쓰고, **Open session**이 다시 읽습니다. 이 세션은 이번 릴리스에서 프로젝트 파일에
  들어가지 않습니다.

경계 힘은 변 위에서 응력을 직접 적분한 값입니다. 축대칭 성분에서 요약의 `reaction_force`는 그 대신 엔진의 일관된 절점
반력입니다. 두 값은 두 가지로 다릅니다: `reaction_force`는 모서리에서 붙잡은 자유도를 그 모서리가 속한 이름마다 세므로 합이
정의상 다르고, 입구가 미끄럼 없는 벽과 만나는 곳은 전단이 특이해서 메시를 세분해도 벽 힘이 수렴하지 않습니다(배포 관의
벽, 직접 적분: 0.4 mm에서 5.62e-5 N, 0.2 mm에서 5.83e-5 N, 0.1 mm에서 5.95e-5 N, 0.05 mm에서 6.16e-5 N). 미충족(2026-12-22 등록, 입구 유량 보정 뒤 2026-12-23에 다시 잼): 배포 관의
지정 이름마다 힘과 `reaction_force`가 1e-8 안에서 같음(입구 3.6e-2, 벽 7.5e-2, 출구 0.24로 잼), 그리고 경계 힘의 평형이
가장 큰 힘의 1e-8 안(기둥 채널 8.3e-3, 관 3.3e-3으로 잼). 평면 쿠에트 유동에서는 힘이 닫힌 해와 1e-15 안에서 같고
평형은 1e-16입니다.

표 옆에는 힘이 근삿값이라는 것과, 스토크스 유동이면 힘과 체적력이 평형에서 얼마나 벗어나는지를 적습니다. 사후 분석
(2026-12-22): 경계 자유도마다 절점 잔차를 쓰고 모서리는 그 이름들이 나눠 갖는 힘은 1e-15로 평형을 이루었고, 쿠에트와 평면
푸아죄유 유동에서 정확했으며, 한 이름만 붙잡은 자유도에서 엔진의 반력과 같았습니다. 그러나 모든 크기에서 직접 적분보다 고운
메시 기준값에 더 가깝지는 않았습니다(입구가 벽과 만나는 곳의 전단은 특이해서, 메시를 세분할수록 벽 힘이 계속 커집니다).
그래서 화면은 직접 적분을 그대로 씁니다.

미충족(2026-12-22, 등록 기준): 쿠에트 기록 고정물을 float32 지도마다 그 지도의 가장 큰 값의 1e-6 안에서 비교하면
Haswell, Sandybridge, Nehalem, Prescott 커널에서 맞지 않습니다(최대 1.3으로 잼). 닫힌 해에서 u_y와 압력이 정확히 0이라
기록에 반올림 오차만 남기 때문입니다. 유동의 척도(가장 큰 속력, μ U / L)에 대해서는 2.2e-14 안에서 같습니다.

검사:
- `tests/simcase/test_studio_physics2d.py`: 경로와 `simcase.run`(모든 배열의 SHA-256), 힘과 쿠에트·시험이 만든 평면
  푸아죄유 기록·시험 자체의 적분, 수지, 메시 전후의 거부, 수렴하지 않는 실행, 취소, 기록 고정물, 유선과 유선 함수(쿠에트,
  푸아죄유, 강체 회전, 공동), 화살표와 그린 값과 numpy, 보이는 수, 설정자의 단위와 읽기 도구, 세션, 시험 자체의 어댑터가
  틀을 그대로 지나가는지.
- `studio_physics2d.cjs`: 낱말, 오래된 결과 표시, 시험 어댑터가 화면 틀을 지나가는지, 설정자, 세션.
- `tools/studio_browser/physics2d_browser.mjs`: 로컬 브라우저 검사.

### 2D 화면의 자르는 선

모든 2D 화면에 같은 **자르는 선**(`workspace-physics2d-cutline.mjs`)이 있습니다. 두 끝점(m, 기록의 좌표 이름)을 적고
**그리기**를 누르거나, *클릭하면*에서 *자르는 선(두 번 클릭)*을 골라 지도를 두 번 클릭합니다. 선은 지도 위에 그려지고,
그 아래에 표본 수, 선을 따른 보이는 장의 그래프, **CSV 받기**가 나옵니다.
- **장마다 그 차수로 읽습니다.** 각 장은 그 모양 함수로 읽습니다. P0은 삼각형마다 값 하나(열유속, 다르시 유속, 응력),
  P1은 삼각형 안에서 선형, P2는 6절점 2차(꼭짓점에서 λᵢ(2λᵢ − 1), 변 중점에서 4λᵢλⱼ)입니다. 유동의 P2 속도에서는
  네 작은 삼각형 위에서 선형으로 그리는 지도와 다릅니다. 화면은 보이는 장의 차수를, CSV 머리는 모든 장의 차수를 적습니다.
- **음향 압력은 복소 장 하나로.** 음향 기록은 |p|, 위상, SPL을 담고, 기록이 이것들을 복소 압력 하나(`complex`)로 이름 짓습니다.
  자르는 선은 P2 절점에서 p = |p| e^(i 위상)을 다시 만들어 보간하고, 거기서 |p|, 위상, SPL을 얻습니다. 그래서 삼각형 안에서
  ±180도를 지나는 위상을 평균하지 않습니다. 지도와 탐침은 아직 담긴 위상을 그대로 읽습니다(뒤 조각으로 남긴 한계).
- **꼭짓점에만 담은 P2 해는 그렇게 말합니다.** 어떤 기록은 P2 해를 꼭짓점에서만 담습니다: `element_order` 2의 공액 온도,
  `element_order` 2의 다르시 공극 압력, 다공탄성 변위. 자르는 선은 그런 장을 선형으로 읽고, 그래프, 차수 줄, CSV 머리에
  *vertex values; the solution is P2*라고 적습니다. 꼭짓점 사이에서는 해와 다를 수 있습니다(사용자 검사에서 칩 윗면 상류 모서리의
  4.6 K 상승 중 0.64 K까지). 변 중점을 담는 것은 뒤 조각입니다.
- **표본.** 선이 각 삼각형에 들어가고 나오는 곳, 그리고 P2 장이 있으면 삼각형 안에 고르게 8곳입니다.
- **몸 밖은 빈칸이며 0이 아닙니다.** 선이 메시 밖(구멍, 기둥, 영역 바깥)을 지나는 곳에는 표본이 없습니다. 그래프는
  거기서 끊기고 그 구간을 칠하며, CSV는 그곳에 줄이 없고 머리에 그 구간을 적습니다. 가린 삼각형에서 값이 없는 장은 빈
  칸입니다.
- **영역.** 이제 기록은 종류가 영역을 말하면 삼각형마다 영역을 적습니다(`mesh.regions`, `mesh.region_names`). 선이 한
  영역에서 다른 영역으로 넘어가는 점은 쪽마다 한 줄이며, 떠나는 쪽이 먼저이고 각 줄에 영역 이름이 붙습니다. P0 장은
  거기서 뛰고, 연속인 장은 양쪽 값이 같습니다. 종류가 영역을 말하지 않는 기록(접촉의 두 물체)은 메시의 이어진 부분을
  *part 1*, *part 2*로 씁니다. P0 장은 삼각형 변마다 뛰며 그 점에서 두 값을 모두 남깁니다.
- **CSV.** 머리 한 줄에 끝점, 보이는 순간(시간 기록일 때), 모든 장의 차수, 몸 밖 구간을 적습니다. 그 뒤 s, x, y(m),
  영역, 그리고 벡터 자신의 차수로 읽은 성분을 포함한 모든 장의 "제목 (단위)" 열이 옵니다. 수는 ECMAScript가 쓰는
  대로(같은 double로 다시 읽히는 가장 짧은 글자) 씁니다.

검사: `tests/simcase/test_studio_physics2d_cutline.py`는 유동(P2 속도), 공액 열(P0 열유속), 다공성 침투(P0 다르시
유속)와 모든 어댑터의 첫 예제에서 모든 표본을 기록 배열로 시험이 따로 계산한 값과 장 크기의 1e-12 안에서 비교합니다.
유동 기둥의 빈칸, 칩 윗변(영역마다 한 줄, 양쪽 온도 같고 열유속 둘), CSV를 바이트까지도 확인합니다. 일부러 넣은 결함
셋(P2를 선형으로, 빈칸을 0으로, 경계를 한쪽만)이 이 시험을 빨갛게 했습니다. `tools/studio_browser/physics2d_cutline_browser.mjs`는
1440 × 900과 390 × 844에서 모든 어댑터의 첫 예제를 키보드만으로 적은 선으로 실행하고, 빈칸, 경계, 지도 두 번 클릭을
확인합니다.

### 2D 화면의 두 실행 비교

모든 2D 화면은 보이는 실행(a)을 같은 모델에서 남긴 다른 실행(b)과 비교할 수 있습니다. 부품 하나(`workspace-physics2d-compare.mjs`)가
합니다. **두 실행 비교**의 **비교할 실행**에서 다른 실행을 고릅니다. 모든 것은 두 기록에서만 읽으며, 배율로 바꾸지 않습니다.
- **값과 경계는 이름으로.** 값 행은 이름표로, 경계 표는 경계 이름과 열로 짝짓고, 순서로 짝짓지 않습니다. 열은 a, b, b − a,
  (b − a) / |a|입니다. 글로 된 행(엔진, 메시)은 두 글을 보입니다. 한 실행에만 있거나 단위가 다른 행·경계는 빈칸이며 0을 쓰지
  않습니다. |a|가 실행 a에서 그 양의 가장 큰 |값|의 1e-12보다 작으면 백분율은 빈칸이어서 "1e9 %"가 나오지 않습니다.
- **차이 장은 같은 메시에서만.** 두 메시가 비트까지 같으면(절점, 삼각형, 변) **지도에 b − a 보이기**가 b − a를 각 장의 차수
  그대로, 0을 가운데 둔 대칭 색 범위로 그립니다. 탐침과 자르는 선도 그것을 읽습니다. 같은 두 실행은 모든 곳이 0인 장이 되어
  한 색으로 그려집니다.
  값이 없는 곳이 있는 장(가림)은 두 실행에서 그곳이 같으면 차이가 있습니다.
- **차이가 없는 장.** 한 실행에만 있는 장, 두 실행이 다른 단위나 차수로 주는 장, 값이 있는 곳이 다른 장, 수가 아니라 이름인 장은 차이가
  없습니다. 화면이 그 이름과 까닭을 말합니다. 지도가 b − a를 보이는 동안 그런 장은 지도, 탐침, 자르는 선에서 비어 있고 그렇다고
  말합니다. 실행 a의 값이 그 자리에 나오지 않습니다. 실행 a의 등치선, 접촉 표시, 변형된 모양도 차이 위에 그리지 않습니다.
- **소리의 장.** |p|, 위상, 레벨은 하나의 복소 압력에서 나옵니다. b − a의 자르는 선은 각 실행의 압력을 그 실행의 자르는 선과 똑같이
  읽고, 표본마다 |p|, 위상, 레벨을 뺍니다. 위상의 차이는 가까운 쪽으로 재어 −180°에서 180° 사이입니다.
- **다른 메시.** 그렇지 않으면 차이 장이 없고, 화면이 이유(개수 또는 절점 위치)를 말합니다. 그때 자르는 선이 두 실행을 한
  그래프에 그립니다. 실행 a는 실선, 실행 b는 점선이며 각각 자기 메시에서 읽습니다. 곡선을 서로에게 보간하지 않습니다.
- **시간.** 시간 기록은 같은 순간(같은 t, 비트까지)끼리 비교합니다. 실행 b에 그 순간이 없으면 그렇게 말하고 그 순간은
  비교하지 않습니다.
- **주파수.** 주파수 기록도 같은 주파수끼리 같은 방법으로 비교합니다. 1/3 옥타브 대역은 보이는 주파수와 관계없이 대역의 공칭 주파수로
  짝지으며, 대역마다 주파수 개수가 다른 실행끼리도 비교합니다. 한 실행에만 있는 대역에는 차이가 없고, 각 실행의 값에 붙은 말(확실하지
  않음, 판단하지 않음)은 옆에 그대로 나옵니다.
- **오래됨.** 문서의 이전 판으로 한 실행은 비교 안에서 이름으로 말합니다.
- 다른 두 어댑터의 실행(유동 대 공액 열)은 비교하지 않고, 화면이 이유를 말합니다.

검사: `tests/simcase/test_studio_physics2d_compare.py`.
- 자기 자신과의 비교는 값 행의 순서를 바꿔도 모든 곳에서 정확히 0입니다.
- 원기둥을 지나는 유동(P2 속도, P1 압력)과 공액 열(P0 열유속)의 차이 장은 시험이 두 기록의 배열로 따로 뺀 b − a와 같습니다.
  모든 절점에서 정확히 같고, 자르는 선의 표본에서는 차이 크기의 1e-12 안에서 같습니다.
- 입구 속도를 두 배로 한 Stokes 유동은 선형이어서, b의 모든 경계 유량이 a의 두 배와 1e-9 안에서 같습니다.
  등록했으나 미달(2026-12-25): 차이 장이 a의 장과 1e-9 안에서 같음. 기록은 장을 float32로 담으므로, float32 배열 둘의 b − a는
  a의 배열과 float32 반올림만큼 다릅니다. 사후로 보면 |a| + |b|의 2^-23 안에서 같습니다.
- 뚜껑 속도를 두 배로 한 뚜껑 구동 공동의 Navier–Stokes 유동에서, 차이는 시험이 두 기록에서 뺀 b − a이며 a의 장이 아닙니다.
- 다른 메시(더 작은 요소 크기, 또는 개수는 같고 절점을 옮긴 메시)는 차이 장이 없습니다. 자르는 선 위 각 실행의 곡선은 그
  기록 자체의 자르는 선과 바이트까지 같습니다.
- 먼 끝을 바꾼 흡음 덕트에서 b − a의 자르는 선은 모든 표본에서 두 실행의 자르는 선의 차이입니다. 구동을 두 배로 하면 선 전체에서
  a의 |p| 그대로, 20 log10(2) dB, 0°입니다(기록의 float32 안에서).
- 다른 두 어댑터의 실행, 한 실행에만 있는 행, 다른 단위, 빈칸 백분율, 오래된 실행을 각각 검사합니다.

일부러 넣은 결함 셋에 빨개졌습니다: 부호 뒤집기, 다른 두 메시를 절점 번호로 빼기, 행을 순서로 짝짓기.
`tests/simcase/studio_physics2d_compare_rules.cjs`는 작은 기록으로 두 규칙을 봅니다. 시간에 따른 기록은 같은 시각으로
짝짓고(b에서 다른 번호에 있는 같은 시각, 그리고 b에 없는 시각은 이유를 말하고 숫자를 내지 않음), a가 같은 양의 큰 값 옆의
반올림 오차이면 백분율을 비웁니다. 결함 둘이 더 빨갛게 했습니다: 순간을 번호로 짝짓기, 반올림 규칙을 a가 정확히 0일 때로 줄이기. 가림과 위상, 차이가
없는 까닭 하나하나, 그리고 차이 기록에 실행 a의 다른 것이 남지 않는 것도 검사합니다.
`tools/studio_browser/physics2d_compare_browser.mjs`는 유동과 공액 열을 1440 × 900과 390 × 844에서 돌리며, 고르기는 키보드로만
합니다. 첫 실행에서는 입구의 b − a = a를 기대했지만, a가 보이는 실행(2 mm/s)이고 b가 앞선 실행(1 mm/s)이라 −a/2입니다. 그
실행 뒤에 화면이 아니라 스크립트를 고쳤습니다. b − a를 보일 때 자르는 선의 CSV는 이 선형 유동의 모든 표본에서 −a/2입니다.
흡음 덕트의 두 실행(b − a의 CSV와 두 실행 각각의 CSV)과, 한 실행만 닿는 전압이 있는 두 강성의 구동 보도 비교합니다.

### 2D 화면의 시간에 따른 유동

**Problem types**에는 시간에 따른 나비에–스토크스 유동 `flow.transient_navier_stokes2d`([과도 유동](transient_flow.md))도
있으며, `simcase.transient_flow2d_mesh`와 `simcase.solve_transient_flow2d`로 풉니다. **Open example**에 체적력으로 움직이는
채널 유동의 출발 예제가 더해지며, 제목에 그 연구 간격(0.025 s, 2.5 s까지 100단계)을 적습니다. 정상 종류와 이 종류 사이를
바꿔도 조건은 남습니다. 정상 종류에는 연구 시각과 초기 속도가 없고, 새 과도 연구는 0 s부터 0.1 s 간격 20단계로 시작합니다.

- **고치기.** 트리에 **Initial velocity**(주지 않으면 정지)와 **Study times**(시작, 간격, 단계 수)가 더해집니다. 엔진의
  규칙대로 늘 고른 격자입니다. 고르지 않은 시각과 속도·견인력 성분의 시간 표는 적힌 그대로 보이고 남으며("a time table
  (N points), kept as written"), 문서에서 고칩니다.
- **실행.** 검사는 삼각형 수와 풀이 시간의 추정(삼각형 × 단계, 한 기계에서 잰 실행에 맞춤, 추정이라고 밝힘)을 줍니다.
  엔진은 고르지 않은 격자를 풀 때, 곧 메싱 뒤에 제 말로 거부합니다. 기록이 8 MB를 넘을 실행은 메싱 뒤 풀기 전에
  `study.time.values`에서 추정 크기와 함께 거부하며, 문서는 Python(`simcase.run`)과 명령줄에서 모든 순간을 남긴 채
  엔진의 한도(순간 20,001개, 저장 장 2 GiB) 안에서 그대로 풀린다고 말합니다. 함께 실린 예제
  `published_square_cylinder_shedding`은 이 화면에서 돌지 않습니다: 삼각형 2470개에 순간 101개라 기록이 약 8.99 MB가
  되므로 화면이 이 말로 거부합니다. Python에서는 돕니다.
- **순간.** 압력은 time[1:]에만 있습니다(`pressure[k]`는 `time[k + 1]`의 것). time[0]은 초기 속도입니다. 기록은 이
  순간마다 꼭짓점의 |u|, u_x, u_y, p와 P2 속도, 경계 행, 값을 101개까지 남기고, 그보다 많으면 처음과 끝을 넣어 고르게
  101개를 남기며 슬라이더 옆에 그렇다고 적습니다. **Time** 슬라이더는 마지막 순간에서 시작합니다.
- **경계.** 이름마다 깊이당 바깥 방향 유량, 지정 속도 이름마다 엔진의 깊이당 벽 힘(그 모서리에서 속도의 일관된 반력에
  음수를 붙인 것). 두 이름이 나누는 모서리는 둘 다에 들어가므로 만나는 이름들을 더해도 합친 이름이 되지 않으며, 표 옆의
  알림이 그 모서리를 댑니다. 관성과 운동량 유속을 더해야 하므로 힘의 균형은 보이지 않습니다.
- **값.** 순간마다 단계, 그 끝의 뉴턴 잔차, 질량 수지 잔차, 압력 범위, 가장 큰 속력. **Over time**은 이력 셋을 그립니다:
  모든 순간에서 이름마다 바깥 방향 유량, 단계마다 지정 속도 이름의 벽 힘(x와 y), 단계 끝의 뉴턴 잔차(로그 축). 잔차의
  그림은 제목 아래에 닫힌 채 시작하며, 한 번 열면 열린 채로 있습니다.
- **유선**은 그 순간의 속도를 따릅니다. 순간 유선이며 경로선이 아니고, 조작 단추도 그렇게 적습니다(*순간 유선의 시작점을
  놓음*, **순간 유선 지우기**).

등록했으나 미달(2026-12-23): 모든 커널에서 기록 고정물의 float64 수가 각 값 자체 크기의 1e-9 이내. 정규화한 잔차 둘(뉴턴
잔차 약 1e-12, 질량 수지 잔차 약 1e-16)은 반올림 오차이며, Haswell, Sandybridge, Nehalem, Prescott에서 고정물(SkylakeX)과
제 크기의 1.0–3.25배 다릅니다. 다른 수는 모두 2.4e-14 안에서, float32 지도는 5.6e-15 안에서 같습니다. 사후로 정규화
척도(1)에 견주면 잔차는 1.9e-12 안에서 같습니다.

검사: `tests/simcase/test_studio_physics2d_transient_flow.py`(경로와 `simcase.run`, 남긴 순간마다 기록과 결과, 남길 순간,
표로 주는 균일 유동, 출발 예제와 급수(u_max의 6e-3 이내), 거부, 기록 한도, 취소, 기록 고정물)와
`studio_physics2d_transient_flow.cjs`(설정자, 남는 표, 낱말, 슬라이더의 순간),
`tools/studio_browser/physics2d_transient_flow_browser.mjs`(로컬 브라우저 검사).

### 2D 화면의 공액 열전달

두 번째 어댑터는 [`thermal.conjugate2d`](conjugate_heat.md)를 실행합니다. 같은 문서가 푸는 유동이 식히는 고체의
열전달을, `simcase.run`과 같은 메시와 같은 두 풀이로 풉니다(화면의 수는 `simcase.run`의 수와 비트까지 같고, 기록은 결과
배열마다 SHA-256을 남깁니다). **Problem types → Conjugate heat transfer**를 고르면 배포한 물 채널 속 칩이 열립니다.

- **고치기.** 트리에는 유동 모델(나비에–스토크스 또는 스토크스), 재료마다 k(유체, 곧 점성 계수가 있는 재료는 μ, ρ, ρc도),
  경계 이름마다 두 행(유동 조건: 지정 속도, 견인력 또는 응력 없음; 열 조건: 온도, 들어오는 열유속, 대류 또는 단열), 영역마다
  발열, 온도의 요소 차수와 안정화, 요소 크기가 있습니다. 단위는 읽기 도구의 철자입니다(W/(m K); J/(m^3 K); K; W/m^2;
  W/(m^2 K); W/m^3, 그리고 유동의 단위). 마지막 지정 속도는 지울 수 없고, 이 종류가 더하는 유체–고체 벽 `interface`에는
  조건을 줄 수 없습니다. 점성 계수를 비우면 재료가 고체가 되지만, 영역이 쓰는 유일한 유체는 예외입니다. 이 종류에는 유체
  영역이 필요하므로 화면이 재료 이름을 들어 거부합니다(먼저 다른 영역의 재료에 점성 계수를 주세요). 지정 온도나 양의 대류가
  있는 유일한 경계(칩의 입구 `left`)의 열 조건은 아무것도 고정하지 않는 조건으로 바꿀 수 없습니다. 정상 문서에는 어딘가에
  그것이 하나 있어야 하고, 유체가 들어오는 곳에서는 그 입구의 온도가 필요합니다.
- **실행.** 검사가 삼각형 수(4 A / h²)와 메시·풀이 시간을 추정합니다(칩에서 스레드 하나로 맞춤: 삼각형 3,684개 4.4 s,
  15,886개 29 s). 삼각형이 20,000개를 넘는 메시는 메시를 만든 뒤 풀기 전에 `mesh.element_size`에서 거부합니다.
- **결과.** **Colour by**에는 온도(P2는 꼭짓점 값으로 그림), |u|와 속도 성분(고체에서는 0: 고체에는 흐름이 없고, 범례가 이 0이 멈춘 유체가 아님을 적음), 삼각형마다 열유속 크기와 셀
  페클레 수가 있습니다. 화살표와 유선은 유동의 P2 속도를 따릅니다. **Boundaries** 표는 경계 이름마다, 깊이 1 m당,
  그 경계로 들어오는 열(지정 온도의 반력, 열유속, 대류), 나가는 엔탈피, 바깥 방향 유량을 줍니다. **Balance**는 에너지
  수지입니다: 발열 + 전도로 들어온 열 − 나간 엔탈피, 그리고 가장 큰 항에 대한 그 크기(요약의 상대 에너지 수지). 값에는
  영역마다 온도 범위와 평균, 압력 강하, 출구 혼합 평균 온도, 고체마다 유체에 준 열, 가장 큰 셀 페클레 수가 있습니다.
- **경고.** 이 종류의 경고(`W-CELL-PECLET-UNSTABILIZED`, `W-CELL-PECLET-P1-SUPG`, `W-ENERGY-BALANCE`, `W-TEMPERATURE-OUTSIDE-DATA`, `W-BACKFLOW-TEMPERATURE`)는 값 위에
  경로와 함께 나열됩니다. 트리는 경로가 가리키는 행에 표시를 하고, 경고의 버튼은 그 행을 고릅니다.

검사: `tests/simcase/test_studio_physics2d_conjugate.py`(경로를 `simcase.run`과 비교, 보이는 수를 모두 요약과 비교, 경고,
거부, 한도, 설정 도구의 단위를 읽기 도구와 비교, 세션)와 `tools/studio_browser/physics2d_conjugate_browser.mjs`(칩, 경고
하나, 거부된 문서 하나를 너비 1440과 390 픽셀에서).

### 2D 화면의 다공성 매질

세 번째 어댑터는 [`flow.darcy2d`](porous2d.md)를 `simcase.run`과 같은 메시와 같은 풀이로 실행합니다(화면의 수는
`simcase.run`의 수와 비트까지 같고, 기록은 결과 배열마다 SHA-256을 남깁니다). **Problem types → Darcy flow
(steady)**를 고르면 배포한 널말뚝 아래 침투 예제가 열립니다.

- **고치기.** 트리에는 매질(영역 문서의 재료, 또는 직사각형의 물리 항목): 등방 투과도와 점성 계수; 경계 이름마다
  간극 수압, 들어오는 체적 유속 또는 불투수; 영역마다 유체 원천; 중력(보이기만 하고 고치지 않음); 압력의 요소 차수;
  요소 크기 또는 직사각형의 분할 수가 있습니다. 조건이 그대로인 이름은 문서의 순서에서 자리를 지킵니다. 텐서 투과도와
  시간 표는 적힌 그대로 보이고 남습니다. 단위는 읽기 도구의 철자입니다(m^2; Pa s; Pa, kPa, MPa; m/s; 1/s; m, mm, cm).
- **실행.** 검사가 삼각형 수(직사각형은 정확히 2 nx ny, 그 밖에는 4 A / h²)와 시간(널말뚝, 스레드 하나: P2,
  삼각형 101,387개에 14 s)을 추정합니다. 삼각형이 100,000개를 넘는 메시는 메시를 만든 뒤 풀기 전에 거부합니다.
- **결과.** **Colour by**에는 간극 수압(P2는 꼭짓점 값으로 그림)과, 삼각형마다 다르시 유속 |q|와 그 성분이 있습니다.
  화살표와 유선은 삼각형마다 일정한 다르시 유속을 따릅니다. **Boundaries** 표는 이름이 있는 경계마다 깊이 1 m당 바깥
  방향 유량을 줍니다. **Balance**는 바깥 방향 유량의 합에서, 유체 원천이 있으면 그것을 빼고, 가장 큰 유입과
  견줍니다(경계로 들어오는 유입이 없으면 원천과 견줍니다: "… 원천의 …(경계로 들어오는 유입 없음)"). 값에는 엔진의 수지 잔차가 더해집니다.

**시간에 따라**(`flow.darcy_transient2d`; **Problem types → Darcy flow in time (storage)**를 고르면 위쪽 압력이 시간 표로
떨어지는 배포 배수층 예제가 열립니다). 트리에 저류 계수, 초기 간극 수압, 시간 적분(BDF2 또는 후진 오일러), 해석 시간(0부터
끝 시간까지 정한 걸음 수만큼 고른 시간; 고르지 않은 시간은 문서에서 고침)이 더해집니다. 고른 시간은 배정밀도 수로 적으며,
수천 걸음까지는 BDF2가 받습니다(걸음이 한 걸음의 1e-12 이내로 퍼짐). 그보다 많으면 BDF2에서 **Apply**가 걸음 수를 거부하고
더 적은 걸음이나 후진 오일러를 권합니다. 전에는 시간을 15자리로 반올림해, 40 s까지 440이나 700걸음을 고르지 않다며
거부했습니다. **Time** 슬라이더는 마지막 순간에서
시작해 한 순간의 장, 화살표, 경계 행, 값을 보입니다(키보드의 화살표, Home, End로 움직임). **Over time**은 이름이 있는 경계마다
바깥 방향 유량을 시간에 따라 그리고 보이는 순간을 표시합니다. 기록은 장을 많아야 101개 순간까지 남기고(그보다 적으면 모두,
많으면 처음과 끝을 넣어 고르게) 슬라이더가 보이는 경계 행과 값도 그 순간에 남기며, **Over time**의 이력은 모든 순간을
남깁니다. 그럴 때 슬라이더 옆에 "장, 경계 행, 값은 M개 순간 중 N개만 남김"이라고
적고, 저장한 세션에도 같은 말이 남습니다(기록의 `time.note`). 색 범위는 기본으로 남긴 모든 순간에 걸친 하나의 범위이고,
**Colour range → at this instant**를 고르면 순간마다 제 범위를 쓰며, 지도 아래 줄이 어느 쪽인지 적습니다. 그래도 기록이
8 MB를 넘을 실행은 메시를 만든 뒤 풀기 전에 `study.time.values`에서 추정 크기와 고칠 점(해석 시간을 줄이거나 메시를
성기게)을 적어 거부합니다. 문서는 Python과 명령줄에서 그대로 끝까지 실행됩니다. 시간에 따른 실행에는 수지 줄이 없습니다. 저류가 유체 부피를
바꾸므로, 값이 순간마다 유체 부피와 엔진의 유체 수지 잔차를 줍니다.

**압밀**(`mechanics.poroelasticity2d`, 평면 변형의 Biot, Taylor–Hood; **Problem types → Poroelastic consolidation
(Biot)**를 고르면 Terzaghi 기둥이 열립니다). 트리에 골격(영률, 0 이상 0.5 미만의 푸아송 비, 0 초과 1 이하의 Biot 계수)과
경계마다 역학 조건(성분마다 변위를 주는 지지, 견인력, 또는 견인력 없음)이 더해지고, 요소 차수는 없습니다. **Colour by**에는
|u|와 변위 성분(P2 변위의 꼭짓점 값), 체적 변형률, 유체 함량, 유효 응력 σ'xx, σ'yy, σ'xy가 더해지고, **Boundaries** 표에는
그 순간의 이름마다 반력, 가한 힘, 평균 변위가 더해지며, **Over time**은 가장 큰 변위를 그리고, 값에는 엔진의 힘 수지 잔차가
더해집니다.

검사: `tests/simcase/test_studio_physics2d_porous.py`와 `tools/studio_browser/physics2d_porous_browser.mjs`(널말뚝,
배수층, Terzaghi 기둥을 너비 1440과 390 픽셀에서).

### 2D 화면의 전기화학

**Problem types → Electrochemistry (secondary)**와 **(tertiary)**는 [두 전기화학 형식](electrochemistry2d.md)을 이 종류
자체의 메시와 풀이로 실행합니다(`simcase.electrochemistry2d_mesh`, `simcase.solve_electrochemistry2d`). **Open example**에
2차 전지, 2성분 층, 시간에 따른 다공 전극이 더해집니다.

- **고치기.** 트리 행마다 값이 있습니다.
  - 온도;
  - 전극마다 반응 속도식, 교환 전류 밀도, 전위, 전달 계수, 평형 전위, 3차이면 전자 수;
  - 지정 전위, 들어오는 전류 밀도, 집전체 전위;
  - 벌크 경계의 농도와 전위, 화학종 유속, 지정 농도;
  - 다공 전극과 다공 매질의 수;
  - 화학종마다 전하수와 확산 계수;
  - 초기 농도, 시간에 따른 실행의 고른 해석 시간, 요소 크기.

  값은 쓴 그대로(수와 단위) 들어가고 읽는 쪽이 정합니다: 칸마다 그 경로에서 종류가 읽는 양을 가리키고, 이름표는 `GET /api/quantities`에서 가져온 그 양의 메뉴를 보입니다(화면은 제 단위 목록을 따로 두지 않음). 검사 경로가 편집마다 답하고, 거부는 그 행에 보입니다. 화면 스스로는 수와 단위가 아닌 값만 거부하므로, 읽는 쪽이 받는 것을 모두 받고(전달 계수 1.5, 공극률 1, 전위 없는 벌크, 25 degC, 위 첨자로 쓴 A/m²) 읽는 쪽의 단위만 내놓습니다. 화학량론, 반응 차수, 기준 농도는 읽기 전용이고, 수송은 다른 예제를 열어 바꿉니다.
- **Colour by:**
  - 전해질 전위 φ(V);
  - 다공 전극이 있으면 전극 전위 φ₁(V). 엔진은 다공 전극 안에서만 주므로, 다른 곳은 회색으로 그리고 지도 아래에 "outside the porous electrodes: no solid phase"(다공 전극 밖: 고체상 없음)라고 적으며, 그곳의 탐침은 "no value"(값 없음)를 읽습니다. 회색은 삼각형의 영역에 따라 삼각형 단위로 칠합니다: 두 전극 사이의 한 요소 두께 분리막은 절점이 모두 전극 위에 있어도 고체상이 없습니다. 이보다 앞선 기록은 절점 단위 가림을 그대로 두고 예전처럼 읽힙니다;
  - 3차이면 화학종마다 농도(mol/m³).

  엔진이 전류 밀도를 주지 않으므로 화살표는 없습니다. 시간에 따른 실행에서 첫 상태는 전위에 대해 해가 아니라 해석기의
  시작값(0 V)을 담습니다: t = 0에서 φ와 φ₁은 회색으로 그리고 "at t = 0 the potential is the solver's start, not a
  solution"(t = 0의 전위는 해가 아니라 해석기의 시작값)이라고 적으며, 탐침은 "no value"를 읽고, 모든 순간에 걸친 색 범위는
  그 상태를 뺍니다. t = 0의 농도는 초기값이므로 그립니다. (기록의 장은 값이 없는 순간을 `no_value_at`으로 적습니다. 그것이
  없는 기록은 예전처럼 읽힙니다.)
- **경계.** 어떤 열쇠가 이름을 대는 경계마다 한 행이고, 숫자는 모두 실행의 요약에서 옵니다.
  - 그 조건;
  - 깊이당 들어오는 전류. 열의 제목이 "+ into the electrolyte"(전해질로 들어가면 +)라고 말합니다: 전극의 양극 전류는 양수입니다;
  - 문서에 깊이가 있으면 그 깊이에 걸친 합;
  - 반응 전극의 가장 큰 과전압 |η|;
  - 3차이면 화학종마다 깊이당 들어오는 속도.

  다른 경계는 절연입니다(`I-DEFAULT-BOUNDARY`, 다른 알림·경고와 함께 나옴).
- **수지.** "inward currents sum to S A/m; relative charge balance R"(들어오는 전류의 합과 상대 전하 수지). 상대 수지는 요약의 값입니다.
- **시간에 따라.** 슬라이더가 실행의 상태를 넘깁니다. 상태 0은 초기 상태입니다: 그 행은 —이고, 값은 "initial state: nothing solved yet"(초기 상태: 아직 풀지 않음)입니다. 이력은 경계마다 들어오는 전류를 시간에 대해 그립니다.
- **수렴하지 않는 풀이**는 물리 항목에서 `E-SOLVE-STOPPED`로, 엔진의 말로 거부됩니다.
- **한계.** 추정이 30초를 넘는 실행은 먼저 묻습니다("This run takes about N s … Run it?", **Run**과 **Not now**; Escape는 Not now). 메시를 만든 뒤, 풀기 전에 다음을 거부합니다:
  - 삼각형 100,000개 초과(삼각형 176,048개의 2차 전지가 한 스레드로 11.8초);
  - 8 MB를 넘는 기록.

  거부마다 추정치, 바꿀 것, 그리고 Python과 명령줄에서는 문서가 끝까지 돈다는 것을 말합니다.

검사: `tests/simcase/test_studio_physics2d_electrochem.py`, `tests/simcase/test_electrochemistry2d_exports.py`,
`tools/studio_browser/physics2d_electrochem_browser.mjs`(2차 전지, 다공 전극 시간 실행, 확인, 늦은 답을 너비 1440과 390
픽셀에서).

### 2D 화면의 접촉

**Problem types → Contact (2D)**(접촉(2D))는 [2D 접촉 종류](mechanics_contact2d.md)를 그 종류의 메시와 풀이
(`simcase.contact2d_mesh`, `simcase.solve_contact2d_meshed`)로 네 경로 모두에서 풉니다: 마찰 없음 또는 쿨롱 마찰, 작은
또는 큰 미끄러짐. **Open example**(예제 열기)에 블록을 누르는 원기둥과, 마찰과 함께 누르며 미끄러뜨리는 원기둥이 더해집니다.

- **고치기.** 트리 행마다 값을 나열합니다: 재료마다 영률과 푸아송비; 미끄러짐, 모든 짝의 마찰 계수와 승수(마찰이 있을 때);
  짝마다 그 짝의 마찰 계수와 강체 면의 수(원기둥의 중심, 반지름, 변위, 직선의 점, 법선, 변위); 하중 경로의 하중 계수(쉼표로
  나눈 목록)와 강체 면마다의 이동(x, y 행); 지정 변위와 견인력; 요소 크기. 칸마다 그 자리에서 종류의 읽는 쪽이 읽는 양의 단위(그
  메뉴, `/api/quantities`에서)를 나열합니다. 화면은 값이 수와 단위인지만 보고 쓴 그대로 쓰며, 단위·부호·범위에 대한 읽는
  쪽의 거부는 그 행에 보입니다. 하중 경로의 열은 한 길이를 지킵니다. 고치지 않은 칸은 문서의 값을 그대로 두므로(그 표기, 하중
  계수의 맨 목록, 경고를 받아들인 양) 고치지 않고 Apply를 눌러도 바뀌는 것이 없습니다. 경고를 받아들인 양을 고치면 그
  받아들임은 남습니다. 형상, 접촉면, 강체 면의 모양은 문서에서 고칩니다.
- **변형 모양.** 외곽선을 x + s·u에 그리고, 변형 전 외곽선은 가늘게 남깁니다. 배율 s는 실행 전체에서 가장 큰 |u|가 영역
  크기의 5%가 되도록 시작하며, **Deformation scale**(변형 배율)로 고치고, 지도에 "deformed ×s"(변형 ×s)라고 적습니다. 탐침은
  변형 전 위치와 그곳의 u를 읽습니다. 변위는 속도가 아니므로 화살표와 유선이 없습니다.
- **Colour by**(색칠): 걸음마다 |u|, u_x, u_y(m); 마지막 걸음에서만 σ_vM, σxx, σyy, σxy(Pa). 다른 걸음에서는 그것들을
  그리지 않고 "σ_vM is given at the last step only"(σ_vM는 마지막 걸음에서만 주어집니다)라고 적으며, 색 범위는 마지막 걸음의
  것입니다.
- **짝을 따라.** 보인 걸음에서, 종속면의 첫 절점부터 잰 호 길이에 대한 접촉 압력(마찰이 있으면 접선 견인도, 점선) 그래프와,
  제 축의 간격. 절점은 면을 따라 놓입니다(종류는 절점 번호 순으로 줍니다). 한 줄로 이어지지 않은 면은 이어진 부분마다
  곡선 하나이고, 틈을 건너 잇지 않습니다. 가장 큰 압력은 그 짝의 행의 값입니다. 종속 절점마다 지도와 그래프에 모양으로
  표시합니다: 열림은 속 빈 원, 마찰 없는 접촉은 채운 원, 붙음은 채운 네모, 미끄럼은 채운 세모, 짝 없음은 가위표. 그래프 아래
  줄이 보인 걸음에서 각각을 셉니다.
- **경계.** 보인 걸음에서 접촉 짝마다 한 행, 실행 요약에서: 깊이당 힘(x, y; 종속 몸체가 받는 힘), 접촉 폭, 가장 큰 압력,
  능동 절점, 마찰이 있으면 붙음·미끄럼 절점, 짝 없는 종속 절점. 지정 경계마다 한 행은 그 절점들에서 종류가 낸 절점 반력의
  합입니다. 힘은 깊이 1 m당, N/m이며, 열 제목과 표 아래 설명에 한 번 적습니다. `W-CONTACT-LARGE-SLIDING`은 그 짝의 행을
  표시하고 sliding: large를 쓰라고 말합니다.
- **균형.** "applied (x, y) N/m, reaction (x, y) N/m, imbalance (x, y) N/m"(가한 힘, 반력, 불균형), 요약의 값(마지막 걸음).
- **하중 경로를 따라.** 슬라이더는 "step k of K: load factor f; top moved (x, y) mm"(K걸음 중 k번째: 하중 계수 f; top 이동
  (x, y) mm)라고 읽고, 행, 값, 장, 분포, 표시는 그 걸음의 것입니다. 마찰 없는 작은 미끄러짐 실행은 한 번 풀므로 슬라이더가
  없습니다. 101걸음까지 장을 남기고, 더 긴 경로는 고르게 101걸음을 남기며 그렇다고 적습니다(종류는 200걸음까지 받습니다).
- **자리 잡지 않는 하중 경로**는 접촉에서 `E-DOMAIN`으로 거부됩니다. 화면은 거부의 말에서 그 걸음과 마지막으로 자리 잡은
  걸음을 가져와 적고(말이 걸음을 밝히지 않으면 그렇다고 적음), 다음 단계 하나를 줍니다: 그 걸음 앞에 하중 걸음을 더 두거나,
  작은 미끄러짐이면 큰 미끄러짐. 부분 결과는 남기지 않습니다.
- **한계.** 30초 넘게 걸릴 것으로 추정되는 실행(배포한 미끄럼 예제)은 먼저 묻습니다. 메시를 만든 뒤 풀기 전에 절점 × 걸음
  200,000 초과(`physics.<n>.load_path`에서), 삼각형 50,000 초과, 8 MB를 넘는 기록을 거부하며, 거부마다 추정치, 바꿀 것, 그리고
  Python과 명령줄에서는 문서가 끝까지 돈다는 것을 말합니다.

검사: `tests/simcase/test_studio_physics2d_contact.py`, `tests/simcase/test_mechanics_contact2d_exports.py`,
`tests/simcase/studio_physics2d_contact_late.cjs`, 틀의 `tests/simcase/studio_physics2d_path.cjs`,
`studio_physics2d_deformation.cjs`, `studio_physics2d_contact_profile.cjs`, `studio_physics2d_last_step.cjs`.

### 2D 화면의 반도체

**Problem types → Semiconductor (drift–diffusion)**은 [`semiconductor.steady2d`](semiconductor2d.md)를 이 종류의 텐서
격자에서 풉니다. 격자와 훑기는 `simcase.run`과 같습니다(`simcase.semiconductor2d_mesh`, `simcase.solve_semiconductor2d`).
**Open example**에 급격한 pn 다이오드와 MOS 커패시터가 더해집니다.

- **고치기.** 트리에는 다음이 있습니다.
  - 온도, 재결합(SRH와 오제를 확인란으로; 영역별 형식은 쓴 그대로 둠), 방법과 바이어스 걸음. 메커니즘은 모든 반도체 재료가
    그 메커니즘이 읽는 값(SRH는 두 수명, 오제는 두 오제 계수)을 줄 때만 켤 수 있습니다. 그렇지 않으면 화면이 재료와 빠진 키를
    말하고, 그 키는 문서에서 넣습니다(재료 양식은 재료가 이미 주는 값만 고칩니다). 메커니즘을 끄면 그 메커니즘만 읽는 값을
    반도체 재료마다 지우고(읽기 도구는 읽지 않을 값을 거부함), 화면에 실행 취소가 없으므로 상태 줄이 지운 값을 그 값과 함께
    적습니다;
  - 반도체 영역마다 도너·억셉터 농도. 칸마다 수와 단위를 읽는 쪽의 어느 표기로든(1/cm^3, 1/m^3, cm^-3, m^-3) 적습니다.
    값은 쓴 그대로 문서에 들어가며 변환하지 않고, 고치지 않은 칸은 문서의 글을 그대로 두므로 고치지 않고 Apply를
    눌러도 바뀌는 것이 없습니다. 칸 옆에 다른 단위의 값이 입력하는 대로 보입니다("= 1e+23 m⁻³"). erf 접합 문서는 대신
    그 다섯 값을 고칩니다;
  - 접점마다 전압(한 값, 또는 훑기: 쉼표로 나눈 V 목록)과 게이트의 미드갭 기준 일함수(게이트 일함수에서 반도체의 진성 준위를 뺀 값;
    칸의 설명이 교과서 φ_ms에서 바꾸는 식을 줍니다). 종류와 경계는 읽기 전용입니다;
  - 재료마다 이 종류가 읽는 값, 그리고 요소 크기.
- **훑기.** 슬라이더가 실행의 점을 넘깁니다. 점 0은 "equilibrium (every contact at 0 V)"(평형, 모든 접점 0 V)이고,
  점 k는 "bias point k of M: anode 0.4 V, cathode 0 V"입니다. 장은 많아야 101개 점만 남기고, 더 많은 점을 버리면
  "fields kept at N of M points"라고 적습니다(전류와 값은 모든 점). 색 범위는 기본으로 모든 점에 걸치고, 이 점만으로 고를
  수 있습니다.
- **Colour by:**
  - ψ(V);
  - n과 p(m⁻³)는 **로그 눈금**. 바닥 1 m⁻³보다 작은 값은 바닥 색으로 그리고 지도 아래 줄이 그렇다고 말하며, 탐침은
    참값을 읽습니다;
  - 전자와 정공의 준페르미 전위(V);
  - 순 재결합률 R(m⁻³ s⁻¹, 선형이고 부호 있음: 생성은 음수).

  엔진은 절연체에 운반자가 없습니다. 그래서 ψ를 뺀 모든 장에서 절연체 절점을 회색으로 그리고, 지도 아래에
  "insulator: no carriers"(절연체: 운반자 없음)라고 적습니다. 그곳의 탐침은 "no value"(값 없음)를 읽고, 색 범위는
  그 절점을 뺍니다. 이 종류는 전류 밀도를 주지 않으므로 화살표는 없습니다.

  준페르미 전위는 열전압 kT/q에, R은 반도체의 n_i / (τn + τp)에 견줍니다. 전류가 흐르지 않는 곳(모든 게이트
  전압의 MOS 축전기)에서는 반올림 오차 말고는 0이므로, 화면은 이를 한 색으로 그리고 지도 아래에 "zero to round-off"라고
  적습니다.
- **접점.** 보이는 점에서 접점마다 한 행이고, 숫자는 모두 실행의 요약에서 옵니다.
  - 종류와 경계;
  - 전압;
  - 들어오는 전류와 그 전자·정공 몫;
  - 반올림 한계와, 전류가 그 아래인지.

  반올림 한계 아래로 표시된 전류는 숫자 대신 "below rounding (scale … A/m)"(반올림 아래)로 읽습니다. 누설이 아니라
  반올림 잡음이며, 행의 비고가 그렇게 말합니다. 경로가 접점을 가리키는 요약의 경고는 그 접점 행에 보이고, 나머지는
  **Warnings**에 나옵니다(`W-DEGENERATE`는 도핑 행을 표시).
- **수지.** 그 점의 전류 불균형과 그 한계.
- **전류–전압.** 그래프는 접점마다 log10 |I|를 훑는 접점의 전압(여러 접점이 훑으면 점 번호)에 대해 그리고 부호를
  지킵니다: 음의 전류는 점선 위의 속 빈 점입니다. 축의 범위는 반올림 척도보다 큰 점만으로 정합니다. 척도 이하의
  점은 그 전압에서 아래 가장자리에 회색으로 그리고, 툴팁에 값과 척도를 적습니다. 게이트의 0 A/m는 그리지 않고 범례가
  그렇다고 말합니다. 척도보다 큰 점이 하나도 없으면 그래프는 "every current is below its rounding scale"(모든 전류가
  반올림 척도 아래)라고 말합니다.
- **멈춘 훑기**(`E-SOLVE-STOPPED`). 이 종류는 점을 하나도 돌려주지 않고, 화면은 가장 많이 움직인 접점에서 그 거부를
  보입니다. 그 아래에, 실패한 점과 그 전압, 마지막으로 수렴한 점과 그 전압을 이 종류의 거부가 가리키는 점에서 가져와
  적습니다. 가장 많이 움직인 접점에 대해, 훑는 방향에 맞는 다음 단계 하나를 줍니다: 마지막으로 수렴한 전압 이하에서
  훑기를 끝내라는 것이고, 음의 전압 쪽으로 훑으면 그 전압 이상에서 끝내라는 것입니다. 스스로 다시 풀지는 않습니다.
  (전에는 게이트이면 바이어스 걸음을 줄여도 도움이 되지 않는다고 덧붙였습니다. 엔진의 Newton 풀이가 대칭 소거 순서를 쓴
  뒤로 강반전은 수렴합니다.)
- **한계.** 격자를 만든 뒤, 풀기 전에 거부하고, 추정치와 바꿀 것, 그리고 Python과 명령줄에서는 문서가 끝까지
  돈다는 것을 말합니다.
  - 절점이 20,000개를 넘는 격자(이 종류 자체의 한계는 50,000), `mesh.element_size`에서;
  - 절점-걸음이 400,000을 넘는 훑기, 접점에서. 절점-걸음은 평형에서 세어 바이어스 걸음 하나의 연속 걸음에서 격자
    절점 하나입니다;
  - 8 MB를 넘는 기록. 추정에는 기록이 메시지와 함께 담는 문서의 경고(`W-DEBYE-MESH` 등)도 셉니다.

  코드 전에 한 스레드로 잰 값: pn 다이오드(절점 2,211개, 걸음 33) 6.4초, MOS 커패시터(절점 5,661개, 걸음 47) 46.6초,
  절점 17,190개·걸음 33의 pn 다이오드 98.4초. 이 한계는 엔진의 다음 해석기에서 다시 잴 때까지 잠정입니다.

검사: `tests/simcase/test_studio_physics2d_semiconductor.py`, `tests/simcase/test_semiconductor2d_exports.py`,
`tools/studio_browser/physics2d_semiconductor_browser.mjs`(pn 다이오드, MOS 커패시터, 거부를 너비 1440과 390 픽셀에서).

### 2D 화면의 경계층 손실 음향

**Problem types → Acoustics (boundary-layer losses)**는 `"wall_model": "boundary_layer"`인
[`acoustics.thermoviscous2d`](acoustics_thermoviscous2d.md) 문서를 [다공성 흡음재](acoustics_porous_regions.md)가 있든 없든
`simcase.run`과 같은 메시와 풀이(`simcase.thermoviscous2d_mesh`와 `simcase.solve_thermoviscous2d`)로 실행합니다. 경계층을 풀어
내는 모델(이 종류의 기본값)인 문서는 읽기 전용으로 열립니다. 검사가 유형 행에서 거부하며, Python과 명령줄에서 실행합니다.
**Open example**에는 흡음 덕트(투과 손실), 헬름홀츠 공명기, 강체 벽 위의 폼 층(흡음 계수)이 더해집니다.

- **고치기.** 트리에는 기체의 값, 주변 온도, 주파수(한 단위로 쉼표로 나눈 목록), 조건이 이름을 붙인 경계마다 한 행(그 조건,
  지정 압력·바깥 법선 속도·비 임피던스 중 하나와 값), 다른 경계에 조건을 두는 행, 미끄럼 벽, 투과의 두 끝, 흡음 경계,
  흡음재와 판과 스크린(아래), 요소 크기가 있습니다. 칸마다 이름표에 읽는 쪽의 단위가 적히고, 검사 경로가
  고칠 때마다 그 행에서 답합니다. 고치지 않은 칸은 문서의 글을 그대로 두므로 고치지 않고 Apply를 눌러도 바뀌는 것이 없습니다.
  문서에서 확인한 경고(다공성 영역, 판, 스크린, 대역, `absorption`의 `accept`)는 그 까닭과 함께 보입니다. 흡음재, 판,
  스크린, 대역의 까닭은 여기서 값을 바꾸면 없어집니다. 다른 값에 붙인 까닭이기 때문입니다.
- **흡음재.** [다공성 영역](acoustics_porous_regions.md)마다 행 하나입니다. 양식은 모델, 구멍 속 기체, 그 모델의 값을 묻고, 이어
  골격이 무엇을 하는지 묻습니다. *움직이지 않음*이면 더 묻지 않습니다. *공기를 따라 떠다님*이면 골격의 밀도를 묻습니다. *움직이며
  강성이 있음*이면 영률, 푸아송비, 손실 계수와, 골격이 닿는 벽마다 *붙임*인지 *미끄러짐*인지도 묻습니다. 면에 붙인 막은
  선택입니다. 벽은 화면이 형상에서 알아냅니다. 구멍에 관한 선택 값 하나는 **더 보기** 안에 있고, 값이나 거부가 들어 있으면 열려
  있습니다. 골격이 움직이지 않게 되면 벽의 답과 막도 없어집니다. 재료에는 골격의 값이 남고, 실행이 쓰지 않은 값이라고 알립니다. 값을
  대신 채우지 않으며, 찾아볼 발표된 자료 둘을 적어 둡니다.
- **타공판과 스크린.** [판](acoustics_perforated_plates.md)과 [스크린](acoustic_screens.md)마다 행 하나가 그 값을 한 줄로
  보입니다. 골격이 움직이는 흡음재 위에서는 어떻게 놓이는지도 묻습니다. 판은 골격에 붙거나 앞에 틈을 두고, 스크린은 골격에
  붙어 함께 움직입니다. 골격이 움직이지 않게 되면 붙어 있던 판은 흡음재에 닿은 것으로 적습니다.
- **흡음재, 판, 스크린 더하기**는 무엇을, 그다음 어디에를 묻고, 그것에 필요한 값만 묻습니다. 흡음재는 그려져 있고 기체가 든 영역에
  들어갑니다. 화면이 새 재료를 적고 그 영역에 줍니다. 판과 스크린의 자리는 아직 아무것도 없는 두
  영역 사이의 경계입니다. 고른 경계에 이름이 없으면 화면이 형상의 `selections`에 이름을 적습니다. 이 둘 밖에는
  형상에 아무것도 적지 않고 그림도 그리지 않습니다. 영역이 둘이 아니면 자리가 없고, 양식이 그렇게 말합니다. 판의 양식은 고른 것을 따라 바뀝니다(열린 면적
  비율이나 구멍 간격, 계산한 가장자리나 주어진 계수, 흡음재 옆에서만 묻는 닿는지 여부). 적용하기 전까지 이 양식에서 고른 것은 모델에 없고, **Run**도 쓰지 않습니다. 대신 골라 주는 것은 없고, 칸마다 가질 수
  있는 값이 옆에 있습니다. **지우기…**를 열면 무엇이 없어지는지와 그 단추가 나옵니다. 경계의 이름은 남고,
  흡음재의 영역은 다시 기체가 되며 그 재료는 남습니다. 그 위의 판은 더는 흡음재에 닿지 않는 것으로 적습니다. 되돌릴 수 없습니다.
  막 앞의 기체가 흡음재가 되면 실행이 그 막을 거부하며, 움직이는 흡음재의 행에서 막을 지울 수 있습니다.
- **대역으로 주는 주파수.** 주파수 행은 낱낱의 주파수나 [1/3 옥타브 대역](acoustic_bands.md)을 받습니다. 대역이면 첫 대역, 마지막 대역, 대역마다
  주파수 개수를 적습니다. 대역의 투과 손실과 흡음은 주파수 그래프에 계단으로(확실하지 않거나 판단하지 않은 값은 파선), 표에는 그 까닭과
  함께 나옵니다. 행에는 평균을 내는 방법과 Rw를 주지 않는 까닭도 적혀 있습니다.
- **주파수.** 슬라이더가 주파수를 하나씩 보여 주며("f = 500 Hz (4개 중 2번째 주파수)"), 색 범위는 기본으로 모든 주파수
  전체이고 이 주파수만으로도 고를 수 있습니다. 모든 주파수의 장이 기록에 들어가지 않으면 고르게 고른 주파수에서만 장을
  남깁니다("장은 m개 주파수 중 n개만 남김"). 슬라이더는 그래도 모든 주파수를 지나며, 장이 없는 주파수에서는 지도가 비고
  "이 주파수의 장은 남기지 않았습니다"라고 하되 값, 경계 행, 수지, 그래프의 점은 보입니다. (기록은 장이 있는 주파수를
  `steps.fields_at`으로 적습니다. 그것이 없는 기록은 전처럼 모든 순간에 장을 가집니다.)
- **Colour by:** |p|(Pa), p의 위상(도; |p|가 그 주파수의 가장 큰 값의 1e-6 아래인 곳은 회색, "값 없음"), 음압 레벨(dB, 실효
  20 µPa 기준, 20 log10(|p| / (√2 · 20 µPa))). 장은 이 종류의 2차(P2) 압력입니다. 삼각형마다 네 작은 삼각형 위에 그려 꼭짓점과
  변 중점에서 정확하며, 탐침도 같은 작은 삼각형을 읽습니다. 지도 아래의 설명이 이를 말합니다. 속도장은 없으므로 화살표도 없습니다.
  [골격이 움직이는](acoustics_porous_regions.md) 흡음재가 있으면 골격 변위의 크기 |u| = √(|u_x|² + |u_y|²)(m)도 있으며, 다른 곳은
  모두 회색이고 "no moving frame here"를 보입니다.
- **경계.** 조건이 이름을 붙인 경계마다 한 행: 조건, 평균 압력, 평균 바깥 법선 속도(+는 기체 밖으로), 비 임피던스를 각각 실수부와
  허수부로(시간 의존 exp(−iωt)), 실행 요약에서 가져옵니다.
- **값.** 음향 입력 전력, 점성·열·다공성 소산, 임피던스에서 흡수된 전력(2d는 깊이 1 m당 W, 축대칭은 한 바퀴의 W), 두 경계층
  두께, 압력 전달비·전력 투과 계수·투과 손실(끝이 무반사가 아니면 손실 옆에 `W-TRANSMISSION-END`), 흡음 계수(이 종류가 주지
  않으면 "not defined here")와 그 경계의 차단 주파수, 다공성 영역마다 유효 밀도와 체적 탄성률, 다공성 소산 가운데
  움직이는 골격에서 잃은 몫, [스크린](acoustic_screens.md)마다 소산과 전달 임피던스, 타공판마다 소산, 전달 임피던스, 구멍 속 가장 큰
  입자 속도, 선형 모델의 한계와 그 한계에 대한 백분율. 이 백분율은 주어진 구동에서의 값이며, 구동이 두 배면 두 배가 됩니다.
- **수지.** 입력 = 점성 + 열 + 흡수(+ 다공성)(+ 타공판)(+ 스크린)과 그 상대 닫힘. 골격의 몫은 다공성 항 안에 있어 다시 더하지 않습니다: 1e-9 이하면 "balances"(예제에서 잰 가장 나쁜 닫힘의 30배, 표시
  한계), 넘으면 `W-POWER-BALANCE` 경고.
- **주파수에 따라.** 행마다 작은 그래프 하나: 투과 손실, 흡음 계수(정의되지 않은 곳은 끊김), 다공성 소산, 판·스크린·움직이는 골격의 손실을 주파수에 대해
  그리며(한 자릿수를 넘으면 로그 축), 보이는 주파수에 표시합니다.
- **경고**는 그 경로가 가리키는 행에 보입니다. `W-POROUS-RANGE`와 `W-POROUS-MESH`는 다공성 영역과 요소 크기에,
  `W-ABSORPTION-PLANE-WAVE`는 흡음 행에, `W-TRANSMISSION-END`는 투과 행에, `W-BAND-RESOLUTION`은 주파수 행에, `W-BOUNDARY-LAYER-RANGE`는 유형 행에,
  `W-CELSIUS-AS-KELVIN`은 온도에, 기본 경계는 설명으로. 흡음 계수를 구하는데 구동 경계가 둘이면 숫자가 아니라 흡음 행에서 이
  종류의 거부가 보입니다.
- **한계.** 메시를 만든 뒤, 풀기 전에 추정치와 바꿀 것, 그리고 Python과 명령줄에서는 문서가 끝까지 실행된다는 말과 함께
  거부합니다: 이 종류의 미지수 300,000개, 미지수 × 주파수 2,000,000(한 스레드에서 잼: 0.1 mm의 공명기, 미지수 약 158,000개에
  주파수 12개, 101.7 s; 움직이는 골격은 흡음재의 절점마다 미지수를 둘 더하고, 미지수당 시간이 약 두 배입니다), 한 주파수의 장도 8 MB에 들어가지 않는 기록. 기록 한계는 미지수 약 150,000개에서 먼저 걸립니다(0.1 mm의
  공명기는 추정 8.9 MB로 이 한계에 거부됩니다). 30 s가 넘게 걸릴 것으로 추정되는 실행은 먼저 묻습니다.

검사: `tests/simcase/test_studio_physics2d_acoustics.py`, `tests/simcase/test_studio_acoustic_layers.py`,
`tests/simcase/test_studio_acoustic_bands.py`, `tests/simcase/test_acoustics_thermoviscous2d_exports.py`, 틀의
node 시험, `tools/studio_browser/physics2d_acoustics_browser.mjs`(흡음 덕트, 흡음 그래프, 행에서 거부되는 둘째 구동, 늦은 답,
클릭만으로 만든 막 붙은 움직이는 폼, 1/3 옥타브 대역 실행, **Run**과 **Save session** 전에 적고 적용하지 않은 값, 대역별로 비교한 두 실행,
1440과 390 픽셀 폭, 그리고 화면의 수와 같은 문서의 `simcase run` 비교).

### 2D 물리: 위상 최적화와 주기 셀

같은 화면에서 [`mechanics.topology2d`](mechanics_topology2d.md)와
[`mechanics.homogenization2d`, `thermal.homogenization2d`](homogenization.md) 문서를 열고 고치고 실행합니다. **File › Open**, **Open
document**, **Open example**로 열거나 **Problem types**에서 고릅니다(고른 종류의 첫 예제가 열립니다). 실행, 취소, 삼각형 40,000개
한도, 제자리에 보이는 거부, 결과가 모델과 맞지 않는다는 표시, 세션은 위와 같습니다.

- **위상 최적화.** 트리에서 재료, 최적화 숫자(비우면 엔진의 기본값), 경계마다의 고정과 견인력, 체적력, 요소 크기를 고칩니다.
  **Colour by**에는 강성이 쓰는 필터된 밀도와 설계 밀도(둘 다 흰색 0에서 검정 1), 마지막 설계의 |u|가 있습니다.
  **Convergence**는 시작(0단계)과 매 갱신의 깊이당 순응도를 그립니다. **Values**에는 멈춘 이유, 순응도, 부피 비, 마지막 설계
  변화, 마지막 최적성 잔차와 그 뜻을 적은 문장이 있습니다.
- **주기 셀.** 트리에서 셀(전체, 또는 거울 반사한 4분의 1), 평면 조건, 재료, 요소 크기를 고칩니다. 그림은 지역마다 색을 달리한 전체
  셀의 메시이고 **Mesh**로 선을 끕니다. 표는 유효 텐서이며 행과 열의 순서를 적어 둡니다. **Colour by**에는 단위 경우마다의 미세
  장도 있습니다: ε_xx = 1, ε_yy = 1, γ_xy = 1일 때의 응력, 또는 x·y 방향 1 K/m일 때의 열류와 온도의 주기 성분.
- **경고.** 배포 예제는 갱신 60번의 한도에서 멈추고 그 사실을 경고합니다(`W-ITERATION-LIMIT`). 한도를 200으로 하면 184번 만에
  수렴합니다. 문서와 실행의 경고가 모두 장 위에 코드, 위치와 함께 나옵니다. 문서에서 받아들인 경고에는 그 이유도 나옵니다.

실행 중인 최적화의 진행률, 3D 셀, 설계를 모양으로 내보내기는 없습니다.

구현 전인 2026-12-23에 기준을 정했고 Linux, Python 3.12에서 하나를 빼고 충족했습니다. 유동 어댑터의 시험을 바꾸지 않고
통과해야 한다는 기준이 있었으나, 어댑터가 하나라고 가정한 두 줄(종류 목록과 시험용 어댑터의 순번)은 고쳐야 했습니다. 결과 배열은 모두 `simcase.run`과 SHA-256이 같고,
표·곡선·값은 비트까지 같습니다. 화면의 글자는 그 수의 여섯 자리입니다. 칠한 값은 numpy와 최댓값의 1e-6 안에서 맞고 지역은 정확히
같습니다. 경고는 모두 보이고, 세션은 글자까지 그대로 돌아옵니다. 거부 열여섯 개가 종류의 말 그대로 제 행에 보입니다. 일부러 넣은 오류
일곱 개가 모두 잡힙니다. Chromium 1440 × 900과 1280 × 800에서 배포 예제 셋이 열리고 실행되고 저장되며, 콘솔 오류, 정책 위반, 가로
넘침이 없습니다. 다른 브라우저, Windows, macOS는 실행하지 않았습니다.

- `tests/simcase/test_studio_physics2d_solids.py`; `tools/studio_browser/physics2d_solids_browser.mjs`(로컬 브라우저 검사).

### 2D 물리: 정전 구동

같은 화면에서 [`em.electrostatic_actuation2d`](em_electrostatic_actuation2d.md) 문서를 열고 고치고 실행합니다. 접지 전극 쪽으로 당겨지는
탄성 전극입니다. **File › Open**, **Open document**, **Open example**로 열거나 **Problem types**에서 고릅니다(고른 종류의 첫 예제가
열립니다). 이 화면은 전극이 몇 볼트까지 버티는지를 먼저 답합니다.

- **쓸 수 있는 전압 한계**가 이유와 함께 맨 위에 있습니다. 전압이 최대가 되기 전에 기움이나 표면 잔물결 같은 다른 움직임이 먼저 무너지면, 전압
  최댓값이 안전한 한계가 아니라는 것과 한계가 그 몇 배인지를 적습니다. 한계를 찾지 못했으면 그 사실과 곡선이 끝난 곳을 적습니다. 거친
  메시에서는 한계가 실제보다 높게 나올 수 있어, 문서가 주는 주의도 그대로 보입니다. 대칭면에서 자른 것일 수
  있는 모형은 기움을 보지 못한다는 알림도 여기에 있습니다. 그런 모형에서 한계를 찾지 못했으면 그 대칭 안에서의 한계만 말합니다.
- **전압 – 이동** 곡선은 고체가 안정한 곳을 실선, 안정하지 않은 곳을 점선으로 그리고, 쓸 수 있는 한계, 전압 최댓값, 요청 전압을
  표시합니다. 안정한 상태가 없는 요청 전압과, 한계를 찾지 못한 곡선의 끝보다 높은 요청 전압은 전압 축 위에
  표시하고 범례가 둘을 구분합니다. 누르거나 화살표 키로 한 점을 읽습니다.
- **요청 전압** 표에는 상태, 변위, 이동, 힘, 전하, 민감도가 있습니다. **고유진동수**를 정하면 전압을 고정한 진동수 표가 하나 더 나옵니다.
  없는 값은 «—»이고, 옆의 상태가 까닭을 말합니다.
- **상태**에서 요청 전압을, **색칠 기준**에서 그 전압이나 모드의 |u|, u_x, u_y를 고릅니다. 원래 모양 위에 고체만 칠합니다. 간극에서 움직이는
  것은 메시이기 때문입니다. 모드 모양은 질량으로 맞춘 것이라 크기에는 뜻이 없습니다.
- **고치는 값**: 요청 전압, 최대 이동, 모드 수, 고체의 영률·푸아송 비·밀도, 간극의 유전율, 요소 크기. 모양, 지지, 접지는 문서에서 고칩니다.
- **한국어**: 이 어댑터의 화면은 한국어로도 나옵니다(언어 상자 또는 `?lang=ko`). 엔진의 자세한 문장은 영어 그대로입니다.

삼각형이 5,000개를 넘는 메시는 풀기 전에 거부합니다. 시간은 메시보다 빨리 늘어납니다: 클라우드 컴퓨터의 스레드 하나로 한계만 찾는 데 단단한 보(삼각형
4,644개)는 50초, 무른 층(5,146개)은 224초 걸렸습니다.
전압과 모드를 요청하면 더 걸리고(같은 보에 전압 셋, 모드 셋이면 239초), 15분이 지나면 아직 실행 중이라고 알리며, **취소**로 끝낼 수 있습니다. 장이 8 MB 기록에 들어가지
않는 문서도 풀기 전에 거부하고, 줄일 것이 전압인지 모드인지 알립니다. 모양 편집, 변형된 모양, 간극의 장, 실행의 진행률, 3D, 축대칭은 없습니다.

기준 SA1~SA15는 구현 전인 2026-12-23에 정했습니다. Linux, Python 3.12의 결과입니다.

| 확인 | 결과 |
|---|---|
| 화면의 실행과 `simcase.run`: 모든 배열의 SHA-256, 한계·표·곡선 | 비트까지 같음 |
| 화면의 글자와 기록(여섯 자리), 없는 값 | 같음. 모두 «—»와 상태 |
| 칠한 값과 numpy, 간극의 화소 | 최댓값의 1e-6 안. 칠한 화소 없음 |
| 그림 위 곡선의 점, 실선과 점선 | 0.5 px 안. `curve_stable`과 같음 |
| 종류의 말 그대로 제 값의 행에 보이는 거부 | 열 개 모두 |
| 문서와 실행의 경고 | 모두 보임 |
| 저장, 열기, 다시 저장 | 글자까지 같음 |
| 일부러 넣은 오류 | 일곱 개 모두 잡힘 |
| Chromium 1440 × 900, 1280 × 800, 예제 셋 | 콘솔 오류, 정책 위반, 가로 넘침 없음 |
| 다른 어댑터의 시험을 바꾸지 않음 | 화면의 어댑터 목록 두 곳에 하나를 더함 |
| 새 빠른 시험 20초 이하 | 10초 |

실행하지 않은 것: 다른 브라우저, Windows, macOS, 설치된 휠.

- `tests/simcase/test_studio_physics2d_actuation.py`, `studio_physics2d_actuation.cjs`;
  `tools/studio_browser/physics2d_actuation_browser.mjs`(로컬 브라우저 검사).

### 2D 화면의 화학종 수송

**Problem types → Species transport**(화학종 수송)는 [`species.transport2d`](species_transport2d.md)를 정상 또는 시간에
따라(해석 시각마다 TR-BDF2) 이 종류 자체의 메시와 풀이(`simcase.species_transport2d_mesh`와
`simcase.solve_species_transport2d`, `simcase.run`과 같음)로 돌립니다. 기록에는 결과 배열마다 SHA-256이 남습니다.
`flow` 블록이 있으면 풀이가 유동의 모서리 삼각형을 나누고 유동을 먼저 풀며, 기록의 메시는 그 나뉜 메시입니다.
**Open example**에는 배포된 관형 반응기, 스토크스 유동이 있는 채널, 그리고 이 화면 자체의 예제인 비어 있는 상태에서
120 s까지 채워지는 관형 반응기(10 s 간격 12개, 상대 허용 오차 1e-3과 농도 허용 오차 1e-6 mol/m³의 적응 걸음; 한
스레드로 약 2초)가 더해집니다.

- **고치기.** 트리에는 다음이 있습니다:
  - 해석, 정상 또는 시간에 따라. 시간에 따른 해석에서는 모든 화학종이 초기 농도(주지 않았으면 0 mol/m³)와 0부터
    10 s까지 간격 10개의 시각을 얻습니다. 정상으로 바꾸면 시간 해석의 키를 지웁니다;
  - 화학종마다 확산 계수(m^2/s, cm^2/s; 0보다 큼). 영역별 형식과 원소는 보여 주고 적힌 그대로 둡니다;
  - 반응마다 정반응과 역반응 속도 상수의 글(역반응 상수를 비우면 역반응이 없어집니다). 설정기는 0보다 큰 수와
    단위를 받고, 판독기가 그 단위를 반응 차수 n(차수의 합)과 맞춰 봅니다(n = 1이면 1/s, n = 2이면 m^3/(mol s)).
    거절(`E-UNIT-DIMENSION`)은 그 반응의 행에 보입니다. 차수와 아레니우스 기록, 표면 반응은 보여 주고 적힌 그대로
    둡니다;
  - 상수 이류 속도(m/s, mm/s; 비우면 지움)와 온도(K, degC). `flow` 블록은 보여 주고 적힌 그대로 둡니다;
  - (경계, 화학종) 쌍마다 조건 하나: 지정 농도, 들어오는 화학종 유속, 물질 전달(0 이상의 k_m과 c_b), 또는 없음(확산
    유속 0). 쌍은 다른 맵에서 빠지고, 같은 맵에 남는 쌍은 그 안의 자리를 지킵니다. 단위는 판독기의 것입니다
    (mol/m^3, mmol/cm^3; mol/(m^2 s), mol/(cm^2 s); m/s, mm/s, cm/s);
  - 안정화(없음 또는 SUPG)와 요소 크기;
  - 시간에 따른 해석에서는 화학종마다 초기 농도, 끝 시각과 간격 수로 주는 해석 시각(고르지 않은 시각은 보여 주고
    적힌 그대로 둠), 시간 걸음(적응 또는 고정). 허용 오차는 보여 주고 그대로 둡니다.
- **실행.** 검사는 삼각형 수(4 A / h²)와 시간을 추정합니다. 정상이면 삼각형 수 T에 맞춘 비용입니다: 2.5e-6 T^1.4초,
  `flow` 블록이 있으면 6.5e-6 T^1.5초(한 스레드: 관은 삼각형 1,882개, 7,566개, 30,432개, 채널은 2,332–15,226개). 시간에
  따른 해석은 적응 걸음이 시간을 정하므로, 실행 전에는 어떤 추정도 그 시간을 묶지 못합니다. 추정은 가장 빠른
  경우로, 엔진이 적어도 밟는 걸음 수입니다(`simcase.species_transport2d_least_steps`: 적응 걸음이면 galerkin의
  `MAX_STEP_SHARE` 1/8 때문에 시각 간격마다 적어도 8걸음, 고정 걸음이면 한 걸음). 추정 삼각형과 걸음마다 3e-5초로,
  잰 모든 실행 이하입니다(삼각형 8,000개, 간격 100개: 추정 192초, 실제 205초). "적어도 약 …초(가장 긴 시간은
  추정하지 않음)"로 적힙니다. 그 가장 빠른 경우가
  120초를 넘으면 Run이 먼저 묻습니다(Run, Not now). 삼각형이 40,000개를 넘는 메시는 메싱 뒤, 풀기 전에 거절합니다.
  기록이 8 MB를 넘을 시간 해석도 `study.time.values`에서 그렇게 거절합니다. 실행의 경고(풀기 전에는 모름)를 뺀 기록 크기
  추정은 다섯 실행에서 기록보다 2 % 안에서 크게 쟀습니다.
- **결과.** **Colour by**에는 화학종마다 농도(mol/m³)가 문서의 순서대로 있고, 첫 화학종이 먼저 보입니다. 정상
  기록에는 반응마다 반응 속도 밀도와, 반응이 엔탈피를 주면 반응열이 더해집니다. 이 둘은 마지막 상태의 것뿐이라
  시간 기록에는 없습니다. `flow` 블록이 있으면 유동의 압력이 더해지고, 화살표와 유선은 그 P2 속도를 따릅니다. 유동은
  한 번 정상으로 풀므로 모든 순간에 같습니다. 탐침은 보이는 화학종을 읽습니다.
- **경계.** 경계와 화학종마다 행 하나("left · A"), 모든 쌍을 화학종 순으로 보여 줍니다. 열은 종류의 수지에서 얻은
  깊이 1 m당 확산 유입과 이류 유입입니다. 그 화학종에 조건이 없는 경계는 "—"(확산 유속 0)입니다. 시간에 따른
  해석에서 행은 실행 전체의 합으로 모든 순간에 같고, 비고는 "over the whole run"이라고 말합니다. 상태 자체의 수지는
  출력 간격이 아니라 엔진의 마지막 내부 걸음의 것이기 때문입니다.
- **값.** 화학종마다 최소 농도와 0 아래 절점 수(시간 해석에서는 그 순간), 수지 닫힘과 생성, 가장 큰 셀 페클레 수,
  정상이면 뉴턴 반복 수와 잔차, 시간 해석이면 실행의 받아들인 걸음과 버린 걸음. `flow` 블록이 있으면 유동의 순 체적
  유량 비율과 가장 큰 |div u|·h/U를 관문이 아닌 보고로 더합니다. 경고(`W-INFLOW-NO-INLET`)는 경로와 함께 나열되고,
  트리는 각 경로의 행을 표시합니다.
- **시간에 따라.** 기록은 많아야 101개 순간의 장과 값을 남깁니다(더 많지 않으면 모두, 아니면 처음과 마지막을
  포함해 고르게). 상태 0은 초기 상태이며 모든 상태가 해석 시각에 있습니다. **Over time**은 화학종마다 총량 Σ wᵢ cᵢ
  (깊이 1 m당 mol, wᵢ는 집중 절점 면적)를 모든 해석 시각에서 그립니다.
- **진행.** 시간 해석은 실행 중 **Cancel** 옆에 진행을 보여 줍니다(틀의 진행 줄): 마지막 해석 시각 중 도달한 시각,
  받아들인 걸음과 버린 걸음, 지금까지의 초. 종류의 풀이가 받아들인 걸음마다 알리며 읽기만 합니다(없어도 결과는 같음).
  정상 실행에는 없습니다.
- **문서에서.** 화학종 목록과 양론, 차수, 아레니우스 기록, 표면 반응, 원소별 수지, 유동 블록은 문서에서 고칩니다.

검사: `tests/simcase/test_studio_physics2d_species.py`(경로와 `simcase.run`, 남긴 순간마다 기록과 결과, 남긴 순간,
한계와 크기 추정, 거절 아홉과 수렴하지 않는 풀이, 취소, 상태 경로로 본 시간 해석의 진행, 기록 고정 자료), `tests/simcase/test_studio_physics2d_species_page.py`(화학종마다
그리기와 탐침, 설정기 단위와 판독기, 행에 보이는 거절과 경고, 세션과 이전 Studio의 거절),
`studio_physics2d_species.cjs`(설정기가 배포 관을 쓰기, 설정기와 그 제거, 거절, 적힌 그대로 두는 것, 낱말).
저장된 메시 위의 기록 고정 자료(정상 관과 채워지는 관의 세 순간)는 한 스레드의 SkylakeX, Haswell, Sandybridge,
Nehalem, Prescott 커널에서 float64 수마다 그 척도의 2.6e-13 안에서, float32에서는 정확히 맞았습니다(2026-12-23). 채워지는
관의 고정 자료는 galerkin이 적응 걸음마다 출력 간격의 1/8을 넘지 않게 한 2026-12-24에 다시 썼습니다(받아들인 걸음 41 대신 45,
버린 걸음 0). 2027-01-01에는 SkylakeX에서 1.2e-16, Haswell에서 3.7e-14 안에서, float32에서는 정확히 맞았고 걸음도 45로
같았으며, 이는 보고할 뿐 시험하지 않습니다. 채워지는 관의 전체 실행은 받아들인 걸음 125이며, 그 시험은 걸음을 135로
묶습니다(2027-01-01 결정으로 60에서 올림). 크기 검사는 경고를 뺀 기록과 추정을 견줍니다. 실행의 경고는 풀기 전에는
모르기 때문입니다. 수렴하지 않는 풀이의 거절 사례는 고정 걸음의 2A → B, k = 1e20입니다. 앞의 사례(k = 1e12인 정상 관)가 이제
수렴하기 때문입니다. `tools/studio_browser/physics2d_species_browser.mjs`는 관의 두 실행(다른 속도 상수)을 비교하고(지도, 탐침,
표의 b − a), 채널이 관을 바꾼 뒤 관을 그 실행과 함께 되살립니다(B2, 1440, 1280, 390 픽셀).

## 3D 골조

**Library → 3D frames**를 고르면 곧은 보와 트러스 부재로 된 골조를 만들고 하중을 주고 실행합니다. 이 화면은
[3D 골조](frame3d.md)의 세 문서 유형 `mechanics.frame3d`(정적), `mechanics.frame_modes3d`,
`mechanics.frame_buckling3d`와 [대변위 골조](frame_large_displacement3d.md)의 경로
(`mechanics.frame_large_displacement3d`, 아래)를 `/api/frame/run`으로 실행합니다. 처음에는 수평 하중을 받는 문형 골조를 엽니다.
이 화면의 경로(`/api/frame/check`, `/api/frame/run`, 단위 바꾸기의 `/api/form/convert`)는 `application/json` 본문만
받고(아니면 415) 32,000,000바이트까지 받습니다(넘으면 413). 실행 한도의 골조와 그 단위 바꾸기는 몇 메가바이트이기
때문이며, 다른 화면의 본문 경로는 1 MiB를 그대로 둡니다.

- **열기.** **Open example**은 함께 배포하는 다섯 문서를 보여 줍니다: 문형 골조, 끝 하중을 받는 외팔보, 보의 모드,
  기둥의 좌굴, Lee 골조(대변위). **Open document**는 문서 파일을, **Open session**은 이 화면의 세션 파일을 읽습니다. 파일에 없는
  실행이나 편집이 있는데 다른 골조를 열면 먼저 묻습니다. File › Save(Ctrl+S)는 실행이 있으면 세션을, 없으면 문서를 저장합니다.
  다만 탭에 프로젝트가 있으면 프로젝트를 저장하고, 그 파일에는 골조가 들어가지 않습니다. 저장 창과 저장한 뒤의
  알림이 그렇게 말합니다. **Save
  document**(문서 행)는 문서를 고치기 전에는 파일의 원래 글을 그대로 쓰고, 고친 뒤에는 두 칸 들여쓴 JSON과 마지막
  줄바꿈으로 씁니다.
- **슬롯 표에서 오는 입력 칸.** 화면에는 값에 관한 규칙이 따로 없습니다. `GET /api/form/{type}`은 등록된 모든 물리
  유형에 대해 그 문서에 맞는 슬롯을 답합니다: 경로 패턴, 슬롯 종류, 값 형태, 열거 값, 필수 여부와 기본값, 그리고
  양이면 SI 단위, 단위 메뉴(`physmat.units.menu`), 설명. 골조 화면이 첫 사용처입니다: 칸마다 그 양과 메뉴를 보이고,
  입력은 친 그대로(숫자와 단위, 좌표와 단위 없는 값은 숫자만) 문서에 쓰며, 편집마다 `POST /api/frame/check`가
  답합니다. 벡터의 성분은 쉼표로, 일반 단면의 점은 세미콜론으로 나눕니다(`150 mm, 50 mm; -150 mm, -50 mm`). 고치지
  않고 **Apply**를 누르면 `{"unit": "kN", "values": [0, 0, -20]}`처럼 문서가 쓴 꼴이 그대로 남고, 글자로 쓴 개수나
  좌표(`"4"`)는 숫자가 됩니다. 화면이 스스로 확인하는
  것은 칸이 비지 않았는지와 더하거나 빼는 구조뿐입니다: 절점, 부재, 단면, 절점·부재 하중, 스프링, 고정 목록, 해제,
  또는 슬롯 표가 그 자리에 허락하는 키.
- **언어.** 작업 공간에서 고른 언어(영어나 한국어)를 바로 따릅니다. 언어를 바꿔도 문서, 실행 결과, 보고 있는 단면력도와
  배율, 돌려 놓은 시점, 칸에 쳤지만 아직 적용하지 않은 글이 그대로입니다. 숫자, 단위, 문서의 키와 이름, 저장하는 파일은
  두 언어에서 같습니다. 읽는 단계의 메시지는 영어이고, 한국어에서는 그 코드의 짧은 한국어 문장이 앞에 옵니다.
- **편집.** 트리는 문서, 절점, 단면, 부재, 지지(고정 성분, 스프링, 지정 값), 하중(정적과 좌굴), 해석 값(길이 단위,
  분할, 계산점 수, 모드 수, 비틀림 좌굴), 단위를 보여 줍니다. 지지는 `clamped`(여섯 성분 모두), `pinned`(ux, uy, uz)나
  성분 목록을 받으며, 칸 옆에 그렇게 적혀 있습니다. 부재를 삭제하면 그 부재의 부재 하중도 함께 없어집니다. 절점의 지지,
  스프링, 하중은 남고, 어느 부재에도 닿지 않게 된 절점은 화면이 이름을 알립니다. **Undo**와 **Redo**(Ctrl+Z, Ctrl+Y)는
  연 골조의 편집을 100개까지 오갑니다. 어느 화면에서나 보이는 모델에만 듣습니다. 라이브러리를 연 동안과 편집
  이력이 없는 화면에서는 꺼집니다. 거부는 유형의 말로, 그 경로가 가리키는 칸에 보이며, 경로를
  담는 칸이 없으면 그 경로가 가리키는 개체(부재, 단면, 하중, 물리 항목)에 보이고, 트리 행에 표시가 붙습니다.
  `W-NODE-ON-MEMBER`는 그 절점에, 실행의 경고는 결과 값 위에 보입니다. 한 조각으로 푸는 부재가 있는 모드·좌굴 문서는 그 부재를 16조각
  이상으로 나누라는 줄을 보입니다. 그 부재 자신의 모드가 풀리지 않기 때문입니다(단순 지지 보의 첫 휨 진동수는
  16조각에서 닫힌 식과 4e-5 안에서 맞음).
- **단위.** **Units** 행은 SI 단위와 메뉴가 같은 양 무리마다 메뉴 하나를 줍니다. 고르면 그 무리의 글자를 모두
  `POST /api/form/convert`에 보내고, 서버가 `physmat.units`로 고른 단위로 다시 씁니다(SI 값은 그대로). 풀리는 경우는
  같습니다.
- **실행.** 확인은 galerkin 부재 수와 한 기계에서 잰 실행으로 어림한 풀이 시간을 줍니다. 실행은 자식 프로세스에서
  읽고 풀고 기록을 씁니다: **Cancel**이 끝내며 아무것도 남기지 않습니다. Studio는 galerkin 부재 21,000개까지
  실행합니다. 등록한 한계는 23,000이었고, 화면 없이 이 경로로 잰 실행(23,725개 55.0 s, 27,729개 80.0 s, 스레드 하나.
  엔진만으로는 29,862개를 51.1 s에 풂)에서 정했습니다. 화면에서 그 한계의 정적 실행은 60 s를 넘었습니다(아래). 그
  측정 뒤, 한계를 넘는다고 잰 크기를 Studio가 내놓지 않도록 한계를 21,000으로 낮췄습니다. 64 MB 기록에는 부재 약
  30,000개(개당 2.1 kB)가 들어가므로 시간이 한계를 정합니다. 더 큰 문서는 풀기 전에 Studio의 말로
  `geometry.frame.subdivision_count`에서 거부하며, 무엇으로 실행할 수 있는지 알려 줍니다: `simcase.run`이나
  `python -m simcase run`에서는 부재 34,510개의 정적 골조가 스레드 하나로 약 2분에 돌았습니다. 유형 자체의 한계는
  200,000입니다.
- **모델 보기.** three.js 보기(끌어서 돌리기, 휠로 확대, 화살표 키)는 절점(분할로 생긴 내부 절점은 작게), 부재,
  그리고 |하중| × 종류마다 하나인 배율의 화살표로 집중 하중을 그립니다. 배율은 범례에 단위와 함께 적습니다("1 kN =
  x m", "1 kN m = x m", "1 kN/m = x m"). 중력은 골조 중심의 화살표 하나입니다. [from, to]의 선하중(범위가 없으면 부재
  전체)은 n = max(2, 1 + ⌈8 (to − from)/L⌉)개의 같은 간격 화살표로 선형 값을 그리고, 화살표 꼬리를 잇는 포락선과
  [from, to]에만 있는 밑선을 더합니다. 국소 축으로 준 하중은 그 부재의 축으로 돌려 그립니다. 기호의 크기는 어느
  배율에서나 모델 크기의 2.5%인 h입니다.
  - 해제는 부재 끝 안쪽에, 해제한 성분마다 표시 하나로 그립니다. rx, ry, rz는 부재의 국소 x̂, ŷ, ẑ에 수직인 반지름
    h/2의 고리(국소 z에 대한 힌지는 국소 x–y 평면의 고리), ux는 ŷ 방향의 짧은 획 둘입니다.
  - 스프링은 절점에서 전역 축으로 그립니다. ux, uy, uz는 −x, −y, −z 방향 길이 2h의 지그재그, rx, ry, rz는 그 축을
    도는 두 바퀴 코일입니다. 크기는 강성을 나타내지 않습니다.

  **모델에 그린 것**은 같은 사실을 키보드와 화면 낭독기를 위해 글로 적습니다. 부재마다 해제와 부재 하중(위치나 범위,
  SI·전역 축의 값, 준 축), 절점마다 스프링과 문서의 강성 글입니다(처음 200행, **Show all rows**로 모두). 온도 하중과 지정 변위는 그리지 않습니다. 해제와
  스프링은 페이지가 가진 문서(실행 뒤에는 그 실행의 문서)에서 그립니다. **Local axes**는
  `galerkin.frame3d.member_axes`로 부재 가운데에 x̂, ŷ, ẑ를 그리고, **Sections**는 단면 윤곽을 실제 크기로 그립니다.
  `tests/simcase/test_studio_frame_glyphs.py`는 모든 기호를 엔진의 입력(galerkin 부재의 해제, `solver_inputs`의
  스프링·집중·선하중, 절점, 조각의 축)과 모델 크기의 1e-12까지 비교합니다.
- **결과.** **Show**는 변형 모양(모든 계산점에서 x + s u, 배율 "× s")이나, 부재마다 국소 평면에서 그린 N, Vy, Vz, T,
  My, Mz 단면력도를 밝힌 배율로 고릅니다(Vy, Mz, N, T는 ŷ 방향, Vz, My는 ẑ 방향). 자동 배율은 가장 큰 값을 모델
  크기의 10분의 1로 그리며, **Scale**로 바꿉니다. 단면력도와 모양은 계산점을 잇는 꺾은선이며, 화면은 계산점 사이를
  계산하지 않는다고 밝힙니다. 부재 안의 집중 하중은 모두 단면력도에 표시하고 "이 하중에서 값이 뜁니다. 계산점 간격은
  x m입니다"를 붙입니다. 집중 하중 위의 계산점은 하중 뒤의 값을 가집니다. 부재를 가리키면 가장 가까운 계산점을 읽습니다:
  부재, 조각, 문서 부재의 시작에서 거리, 값, 그리고 계산점 값이라는 말. 표는 변형 에너지, 가장 큰 변위, 평형 잔차,
  절점별 반력과 스프링 힘, 끝단력(부재 끝 처음 200개, 부재 거르기와 **Show all rows**), 부재별 가장 큰 수직 응력(단면
  점이 없는 단면은 "not available")을 줍니다. 모드·좌굴 실행은 진동수(Hz)와 모드 질량, 또는 하중 배수와 비틀림
  에너지 비율을 나열하고, 하나를 고르면 그 절점 모양을 밝힌 배율로 그립니다. 편집 뒤에는 결과에 낡았다는 표시가
  붙습니다. 모든 수는 유효숫자 네 자리로 보입니다.
- **세션.** **Save session**은 실행 넷까지(`studio-frame-run-v1` 기록) 담은 `{format: "openphysics-studio-session",
  version: 1, application: "frames", document, source, runs}`를 쓰고, **Open session**이 다시 읽습니다.
- **대변위 경로.** `mechanics.frame_large_displacement3d` 문서는 같은 화면에서 경로(하중 제어 또는 호장법)를
  실행하며, 어림·진행·결과는 따로 보입니다:
  - *어림과 시간.* 경로는 galerkin 부재 M개의 수렴 상태 S개에 약 t = c + S·a·(M/1000)^p초가 걸립니다:
    c = 1.60 s, a = 7.44 s, p = 1.73. 이 법칙은 실행 뒤에(사후) 이 경로로, 한 스레드에서, 1·2·4조각으로 나눈 Lee 골조와
    부재 480개·1,800개의 4 × 4 공간 격자로 맞췄습니다. 맞춤에 쓰지 않은 세 실행에서 2배 안이었습니다: 하중 계수 20개의
    3조각 Lee(5.6 s, 어림 5.6 s), 호장법의 3조각 Lee(23.3 s, 24.5 s), 보 기둥 위의 트러스 피라미드(2.0 s, 1.7 s).
    화면은 "약"과 함께 어림의 절반에서 두 배까지의 범위를 보입니다. Studio는 맞춘 기계에서 경로를 60초까지 실행합니다.
    하중 제어에서는 S를 알므로 60초를 넘는 경로를 풀기 전에 크기 말로 거부합니다. 호장법에서는 S를 모르므로 상태 10개만으로
    60초를 넘을 때만 거부합니다. 아니면 시작하고, 60초 뒤에 Studio가 멈추며 그때까지의 상태를 남깁니다("stopped by Studio
    after 60 s at state k, λ = …").
  - *진행.* 실행 중에는 도구 막대가 마지막 상태와 그 λ를 보입니다. **Cancel**은 실행을 끝내고 아무것도 남기지 않습니다.
  - *멈춘 경로.* 멈춘 경로(`E-PATH-STOPPED`: 수렴하지 않는 걸음, 멈춤 조건 전의 `max_steps`, Studio의 60초)는 결과입니다.
    화면은 "…(으)로 가던 중 λ …(상태 k)에서 멈췄습니다: 이유"를 빨간 글씨로 보이고, 그때까지의 상태를 보여 주며, 끝까지
    풀렸다고 말하지 않습니다. 첫 걸음 전에 멈춘 경로는 상태 0을 보이고 그렇다고 말합니다.
  - *상태.* 슬라이더는 상태를 따라 움직이고 상태마다 그 번호를 보입니다. λ는 보이기만 하고 상태를 찾는 데 쓰지 않습니다.
    상태마다 λ, 대칭 접선의 음의 고유값 수로 정한 안정성(0이면 안정, 더 많으면 그 수와 함께 불안정, 계산하지 않았거나
    확인하지 못하면 "정해지지 않음"이며 "안정"이라 하지 않음), |σ|가 가장 큰 곳의 부호 있는 σ(부재, 조각, 절점, 단면점;
    단면점이 없는 단면은 "없음"), 남긴 이유, 그 상태를 가리키는 경고를 보입니다.
  - *곡선.* 나눈 조각의 안쪽 절점을 포함한 모든 절점 가운데 고른 한 절점의 변위 성분에 대한 λ입니다(처음에는 마지막
    상태에서 변위가 가장 큰 절점과 성분). 모든 상태가 점이고, 불안정한 구간은 빨간 점선이며, 임계점은 그 변위
    (`critical_point_displacement`) 위의 마름모입니다. 임계점은 괄호의 상태와 함께 적고, 찾지 않았으면 "찾지
    않음"(`critical_points` false), 하중 제어면 "하중 제어에서는 위치를 정하지 않음"이라고 적습니다.
  - *그림과 끝단 값.* 변형 상태는 배율 1로 그립니다. 각 galerkin 조각은 변위한 절점 사이를 곧게 그리며, 화면이 그렇다고
    말합니다. 남긴 상태는 모든 galerkin 조각의 두 끝단 힘과 모멘트를 그 조각의 공회전 축(함께 보임) 기준으로 적고, 지지
    절점의 반력을 적습니다(성분이 모두 0인 절점은 세기만 하고 적지 않음).
  - *기록.* 모든 상태의 λ, 음의 고유값 수, 부호 있는 가장 큰 σ와 그 위치, 변위 (S, N, 3)을 float64로(base64로 상태당
    32·N바이트) 남기고, 임계점과 그 변위를 남깁니다. 회전, 반력, 끝단력, 축은 64 MB 안에 드는 모든 상태에 남깁니다. 늘
    남기는 상태: 처음과 마지막, 모든 임계점 괄호의 두 끝, 경고가 가리키는 상태, |σ|와 λ가 가장 큰 상태. 나머지는 고르게
    띄워 고릅니다. 늘 남기는 상태가 들지 않는 경로는 크기 말로 거부합니다. 화면은 몇 상태를 전부 남겼는지 말합니다.

기록 `studio-frame-run-v1`은 문서, 요약 값, galerkin 절점과 부재, 문서 부재마다 축, 화면이 보이거나 그리는 계산점 배열
전부(float64), 절점 배열, 모드·좌굴이면 배수(float64)와 모양(float32, 그리기 전용), 그리고 결과 배열마다 SHA-256을
담습니다. 끝난 실행은 기록 256 MB 안에서 남기며, 가장 오래된 것부터 놓습니다.

큰 문서, 헤드리스 Chromium에서 소프트웨어 WebGL(SwiftShader)과 스레드 하나의 서버로 잼
(`tools/studio_browser/frame_large_browser.mjs`):
- 16 × 16칸, 10층 공간 격자를 부재마다 24조각으로 나눈 문서(galerkin 부재 199,920개), 네 번: 확인이 답한 뒤 중앙값
  0.7 s에 모델을 그리고, 포인터 선택은 최대 3.1 ms입니다. **등록, 미충족**: 확인은 중앙값 7.3 s, 6.8–9.6 s(기준 5 s),
  열어서 모델을 그리기까지 8.2 s(기준 5 s). 서버에서 확인은 문서 읽기 2.7 s와 galerkin 부재 만들기 2.8 s이고,
  나머지는 답을 보내고 읽는 시간입니다;
- 등록한 실행 한계 23,000에서, 25 × 24칸, 12층 격자(부재 22,788개), 네 번: **등록, 미충족**, **Run**에서 결과를 그리기까지 정적
  실행은 중앙값 61.4 s, 54.2–62.1 s(기준 60 s)이고, 그중 자식 프로세스의 풀이가 54.0 s입니다. 모드 여섯 개는
  104.7 s(기준 120 s), 기록이 온 뒤 결과를 2.0 s(정적), 1.8 s(모드)에 그립니다(기준 5 s). 실행 한계는 화면 없이 이
  경로로 잰 실행(23,725개에 55.0 s)으로 정했고, 화면은 자식의 시작, 상태 조회, 그리기를 더합니다. 이 측정 뒤 한계를
  21,000으로 낮췄습니다(측정 뒤의 선택이며 판정은 다시 하지 않음). 참고로 화면에서 21,900개는 중앙값 57.0 s, 24 × 22칸,
  12층 격자(부재 20,124개)는 정적 50.7 s, 모드 여섯 개 86.7 s였습니다(세 번).

확인:
- `tests/simcase/test_studio_frame.py`: 저장한 문서를 테스트가 직접 한 편집과 바이트 단위로; 경로를
  `simcase.run`과(배열마다 SHA-256, 기록의 float64 배열은 비트 단위로); 보이는 수를 모두 그 기록 값과; 모든 메뉴의
  모든 단위; 그린 기하를 numpy와; 거부 27개와 실행의 거부를 그 칸에서; 서식·변환 경로; Cancel; OpenBLAS 커널 둘에서
  기록 고정값 다섯.
- `tools/studio_browser/frame_browser.mjs`: 1440 × 900과 390 × 844의 로컬 브라우저 확인.

## 입자와 광선

**Library → Particles and rays**를 고르면 [입자·광선 문서](tracing3d.md)(`em.charged_particles3d`, `flow.particles3d`,
`em.rays3d`)를 실행하고 경로를 볼 수 있습니다. 함께 제공하는 예제 넷 가운데 하나나 문서 파일을 그대로 열고, 고치지 않은 채
자식 프로세스에서 `simcase.run`으로 실행합니다. **Cancel**은 실행을 끝내고 결과를 남기지 않습니다. 15분이 넘는
실행은 그렇다고 알리고, 끝나거나 취소할 때까지 계속합니다. 이 화면은 아무것도
고치지 않고, 세션을 쓰지 않으며, 프로젝트 파일에 들어가지 않습니다. 문서는 편집기에서 고친 뒤 다시 엽니다.

실행이 끝나면 다음을 보여 줍니다.

- 모델 화면의 3D 보기(돌리기, 옮기기, 확대, 키가 같음)에 그린 경로. 구성 요소의 윤곽 안에 그리고, 두 영역 사이의 면은
  옅게 칠합니다.
- 출력 시각을 고르는 시각 막대와 **Play**. 입자는 실행이 저장한 곳에만 그립니다. 두 출력 시각 사이의 경로는 직선이며, 화면에
  그렇게 적습니다. 출력 시각을 늘리면 경로가 더 매끈해집니다. 광선에는 시각 막대가 없고, 꺾인 점을 모두 그립니다.
- 경로 끝의 표시. 모양이 끝난 방식을 뜻합니다. 원은 아직 움직임, 네모는 벽에서 멈춤, 세모는 경계로 나감, 가위표는 추적의
  한도에서 끝남입니다.
- **Colour by**: 끝난 방식, 무리, 속력으로 색칠합니다(광선에는 속력이 없음). **Show arrivals at**: 경계 하나를 고르면 다른
  경로가 회색이 되고, 그곳의 도착 몇 개 중 몇 개를 그렸는지 적습니다.
- 누른 경로의 무리, 번호, 끝난 방식, 시각, 속력이나 광로 길이, 위치.
- 경계별 도착(멈춤, 나감, 도착 시각과 속력 또는 광로 길이의 최소·평균·최대. 도착이 없으면 "—"), 끝난 방식별 경로 수, 그림
  위에 놓이는 [실행의 경고](#실행의-경고).

**한도.** 경로 2,000개와 점 400,000개까지 그리며, 기록이 8 MB를 넘게 되면 더 적게 그립니다. 이때 도착한 경계, 끝난 방식,
무리마다 하나를 먼저 고르고 나머지는 번호로 고르게 고르며, 화면에 "전체 10000개 중 2000개를 그림"이라고 적으며, 표는 여전히 모든 경로를 셉니다. 속력 색은 가장 큰 속력의
1/65535로 반올림하고, 위치는 실행 결과를 32비트 실수로 반올림한 값입니다. 실행은 한 번에 하나입니다. 장은 그리지 않으며
단면 보기, 비교, 동영상 내보내기는 없습니다.

2026-12-23에 그래픽 카드가 없는 4코어 컨테이너에서 쟀습니다(화면 없는 Chromium 1440 × 900, 소프트웨어 렌더링). 예제 넷은
**Run** 뒤 1.4–4.2초에 그려졌습니다. 입자 10,000개, 시각 200개의 실행은 약 30초 걸렸고, 7.6 MB 기록은 도착한 뒤
0.9–1.3초에 그려졌습니다. 표시는 카메라 식의 위치에서 1440 × 900에서 0.25픽셀, 390 × 844에서 0.95픽셀 안에 있었습니다(기준 1픽셀).

미충족(2026-12-23, 등록 기준): 그 기계에서 점 400,000개를 그릴 때 시각 막대를 한 번 옮기는 시간(중앙값) 100 ms. 21번씩 일곱
번 잰 중앙값이 76–108 ms였고 그 가운데 둘이 100 ms를 넘었으며, 한 번에 가장 길게 215 ms가 걸렸습니다. 대부분 그래픽 카드
없이 선을 그리는 시간입니다. 그래픽 카드가 있는 기계에서는 재지 않았습니다.

검사:
- `tests/simcase/test_studio_tracing.py`: 예제 넷과 무리가 둘인 문서에서 기록과 화면이 그리고 적을 내용을 `simcase.run`과
  비교합니다. 한도를 넘을 때의 경로 선택, 거부, 경고, 취소도 검사하고, 일부러 넣은 결함 다섯(바꾼 축, 밀린 시각, 바꾼 끝난 방식,
  빠진 끝점, 그린 경로로만 센 표)을 잡는지 봅니다.
- `studio_open_documents.cjs`, `studio_document_route.cjs`: 함께 제공하는 입자·광선 문서를 **File › Open**으로 열면 이 화면으로 가는지 봅니다.
- `studio_tracing.cjs`: 두 언어의 낱말, 시각까지의 경로, 표시, 색, 고르기, 수.
- `tools/studio_browser/tracing_browser.mjs`: 로컬 브라우저 검사.

## 다중물리 모델: 열 → 광 모드

**Library → Heated silicon waveguide**(“Heat → optical modes · coupled”)를 고르면
[다중물리 문서](multiphysics_document.md)가 열립니다. 한 형상, 한 메시 위의 두 물리를 결합 하나로
잇고 **Run** 한 번으로 풉니다. 템플릿은 6 × 4.5 µm 창 안의 `physmat:SiO2` 위에 놓인
500 × 220 nm `physmat:Si` 코어와, 코어 1.1 µm 위의 2 µm × 100 nm 히터입니다. **Heat 1**은 아래
변을 300 K로 두고 히터 영역을 가열하며, **Modes 1**은 1550 nm 광 모드를 찾습니다. 결합
**Heat 1 temperature → Modes 1 temperature**는 삼각형마다 세 절점 온도의 평균을 넘기고, 광 계산은
그곳에서 n = n₀ + (dn/dT)(T − T_ref)를 씁니다. 히터는 손실 없는 임시 굴절률을 가진 로컬
기록이며, 금속 손실은 이후 작업입니다.

작업 공간은 문서 자체를 편집하므로 양식이 없는 키도 그대로 둡니다. **File › Open…**으로 배포된 [가열 슬랩 예제](../../../../../../examples/simcase/multiphysics_heated_slab.json) 같은
다중물리 문서를 열 수 있습니다.

- **모델 트리.** 컴포넌트 하나(Geometry 1, 쓰인 재료마다 항목 하나인 Materials, 모든 물리가
  공유하는 Mesh 1), 풀이 순서의 자리를 표시한 배지를 단 물리(순환은 주황 번호 하나를 공유),
  결합마다 말로 이름 붙은 항목이 있는 **Couplings**, **Study 1** 노드와 도출된 풀이 순서, 반복 단계가
  있는 **Study**(그룹 이름이 *Study*이므로 트리의 두 항목이 같은 이름을 갖지 않음). Settings는 쉬운 이름을 보여 주고, 파일이 쓰는 이름(물리 type, “Name in file”, 형식 줄,
  결합이면 입력이 소스를 하나 받는지)은 닫힌 **File details** 안에 둡니다. 노드의 빨간 숫자는 그곳에서
  고칠 문제의 수입니다.
- **Add physics**는 설치된 제공자와 그 종류를 매니페스트에서 읽어 포트(단위, 값이 놓이는 곳,
  입력이면 소스를 하나 받는지 더하는지)와 함께 보여 줍니다. 여기서 Studio가 추가하는 것은
  열전달과 광 모드이며, 나머지 종류는 이유와 함께 회색으로 표시됩니다(Joule 가열과 열탄성
  종류는 자기 결합을 스스로 풀므로 시작 화면 애플리케이션으로 남습니다). 두 번째 물리를 더하면
  물리 하나인 모델이 다중물리 모델이 됩니다. **Remove physics**는 그 물리를 가리키던 결합을
  조용히 지우지 않고 고칠 문제로 화면에 남깁니다.
- **Add coupling**은 출력을 고른 뒤 그것을 받을 수 있는 입력 하나를 고릅니다. 나머지는 이유와
  함께 회색입니다(같은 물리, 다른 양, 다른 단위, 이미 소스 하나를 받은 입력). 단일 숫자인 출력은
  예를 들어 *Modes 1 effective index (single numbers, not a map)*처럼 회색으로 나옵니다. 입력 하나를 위해
  열면(Messages의 제안에서 **Add coupling**) From에는 그 입력이 받을 수 있는 출력만 나옵니다: 온도 입력에는
  온도 장만 제안합니다. 전달은 이번 릴리스의
  유일한 방식인 Same mesh입니다. 분명히 이을 수 있는 입력(Heat 1에서 받는 Modes 1 온도)이 있으면
  Messages가 결합을 제안하지만, 직접 추가하기 전에는 아무것도 결합되지 않습니다. 그동안 Modes 1은
  트리, Connections 노드, Settings, Messages에 경고를 답니다: “Temperature input has no source:
  uses n₀ at T_ref (300 K)”. 트리의 **!** 배지는 물리와 문제를 이름으로 가집니다(도움말과 접근성 이름):
  *Modes 1: Temperature input has no source: uses n₀ at T_ref (300 K)*. 결합된 온도가 없으면 광 풀이는 굴절률을 바꾸지 않으므로 모든 재료가
  n₀, 곧 자기 기준 온도에서의 굴절률을 그대로 씁니다(모든 재료의 T_ref가 같을 때만 그 값을
  적습니다). 결합을 지우면 다음 편집까지 **Undo**가 있는 메시지가 남습니다.
- **포트는 끌지 않습니다.** 포트 점은 각 물리가 보내고 받는 것을 보여 주며, 도움말은 짝을 검사하는
  **Add coupling**을 가리킵니다. 트리에서 열전달은 ∿, 광 모드는 λ로 표시해 단일 물리
  애플리케이션과 같습니다.
- **Connections**는 결합으로 그립니다. 풀이 순서 열에 노드를 놓고, 왼쪽에 입력 핀, 오른쪽에 출력
  핀을 단위와 함께 그리며, 결합마다 선 하나를 긋습니다. 포트마다 자기 줄이 있고 점은 노드
  가장자리에 있으며, 선은 결합이 잇는 포트의 점에서 시작하고 끝납니다(Heat 1의 선은 그 아래
  “heat flux”가 아니라 “temperature”에서 나갑니다). 검사에 실패한 결합은 빨간 점선과 짧은
  원인으로 그리고, 물리가 없으면 그림 아래에 나열합니다. 순환은 상자로 묶습니다. 반복 단계가
  없으면 주황, 있으면 파랑입니다. 메시지는 엔진의 기본값을 제안하고, **Accept iteration step**은
  그 값을 `study.loops`에 씁니다(Undo로 되돌림). 값은 Study 1 › Iteration step에서 고칩니다.
- **검사는 편집마다 돌며** `simcase validate`와 같은 규칙을 씁니다. 문제마다 Messages(Show와,
  있으면 한 번에 고치는 버튼: Remove coupling, Use same mesh, 한 물리가 읽지 않는 메시 키 제거,
  Accept iteration step, Fill from physmat), 트리 노드, Settings, 결합이면 그림에 함께 나타납니다.
  엔진의 코드와 문장은 Details 아래에 있습니다. 문제가 남아 있으면 Run이 꺼지고 이유를
  보여 줍니다(“Fix 1 problem in Messages to run”). 결합된 온도를 받으면 모든 광학 재료에
  열광학 계수와 기준 온도가 필요합니다. `physmat:Si`와 `physmat:SiO2`는 이를 갖고 있고, 로컬
  기록에서는 **Fill from physmat**이 physmat 값을 복사해 넣거나(출처를 적음) **Use physmat:…
  instead**가 그 영역을 라이브러리 재료로 바꿉니다.
- **Run study**는 단일 물리 모델과 같은 ▶와 이름으로 모든 물리를 풀이 순서대로 풉니다. ▶는 빈 대체
  텍스트를 가진 장식이라 화면 낭독기는 이름(“Run study”)만 읽습니다. Study 도크는 물리나 반복 단계마다 상태(Waiting,
  Solving…, Done in 0.3 s, 마지막 변화와 함께 Iteration 7 of up to 30, Did not settle, Not run)를
  보여 주고, Connections도 열려 있는 동안 같은 상태를 보여 줍니다. **Stop run**은 엔진의 다음
  단계에서 실행을 멈춥니다. 풀고 있는 물리가 끝난 뒤, 반복 단계 안에서는 지금 반복이 끝난
  뒤입니다. 실패하거나 멈춘 실행은 부분 결과를 남기지 않습니다. Messages가 실패한 물리를
  밝히고, 앞선 완전한 실행은 그대로 남습니다. 스윕은 여기서 검사만 하고, `/sweep`의 [별도 페이지](studio_sweep.md)에서 풉니다(실행 이유에
  적힙니다). 실행 뒤 편집하면 도크와 Connections에서 입력이 바뀐 단계의 행만 **Out of date (last run: Done
  in 0.3 s)**가 됩니다. 단계의 입력은 그 물리, 그 물리로 들어오는 결합, 공유하는 형상·재료·메시·
  스터디, 그리고 그 앞의 모든 단계입니다. 광 모드로 들어오는 결합만 지우면 *Heat 1 · Done in 0.3 s*는
  그대로이고 *Modes 1 · Out of date (last run: Done in 1.2 s)*가 됩니다. 이때 도크 제목은 “Run 1 · the model changed since; press Run to update”, 하단은 “Model edited
  since run 1 · press Run to update”입니다. 실행이 현재 모델의 것인지는 내용으로 정하므로, 손으로
  되돌린 편집(결합을 지웠다가 다시 추가, 또는 Undo)은 다시 현재가 됩니다. 그때 Messages, 도크
  제목, 하단은 같은 문장 “No need to run: Run 1 already has these results. Run study adds a copy with the same values”를
  보여 주어 실행할 필요가 없다는 것을 먼저 밝힙니다(Undo가 선택을 되살렸으면 Messages가 “Also solve
  without heater” is ticked again을 덧붙임). Messages는 **Show Run 1**도 내놓으며, 이 버튼은 모델을 바꾸지
  않고 그 실행을 Results에 보여 줍니다. 세션 파일에서 읽었거나 이 브라우저에서
  복구한 실행에는 풀이 시간이 없습니다: 행은 **From file** 또는 **From this browser**(반복 단계는 *Settled in 7 iterations · from file*처럼
  반복 횟수를 유지), 도크 제목은
  “Run 1 · read from file, not recomputed”(또는 “recovered from this browser, not recomputed”)이고
  하단은 “has the results of the current model”을 덧붙입니다(round 20; 전에는 “press Run to compute it here”). 탭에서 만든 실행은 위 문구를 그대로 씁니다. 이름
  붙은 실행은 광학 애플리케이션처럼 도크 제목과 하단에서 “Run N · 이름”으로 불립니다: “Run 1 · Heater 2e14 ·
  solved from the current model”, “Run 1 · Heater 2e14 matches the model · press Run to solve again”,
  “Model edited since Run 1 · Heater 2e14 · press Run to update”.
- **Also solve without heater**(Run 옆, *(about 1 s more)*)는 광 모드가 결합된 온도를 받는 모델을 열 때 켜져
  있습니다. 결합 실행 뒤 Studio가 같은 실행 경로로 광 모델을 온도 입력 없이 따로 풀어 히터 없는
  열을 채웁니다. 내용이 같은 열이 이미 있으면 건너뜁니다. 광 온도를 정하는 결합이 없는 동안에도
  이 옵션은 그 자리에 남아 꺼진 채 “needs a temperature coupling”이라고 이유를 밝힙니다.
  결합이 돌아오면(다시 추가, Undo 또는 Redo) 옵션은 고른 대로 돌아오고, Messages에
  “Also solve without heater” is ticked again이 덧붙습니다. 레이블은 상자와 연결되어 있어(`for`)
  시간 메모를 포함해 레이블 어디를 눌러도 상자가 켜지거나 꺼집니다. 모델을 열면 상자가 켜져 있으므로 첫
  클릭은 상자를 끕니다(round 19).
- **Results**는 물리마다 한 쪽과 **Coupling check**를 둡니다. 쓰인 풀이 순서와, 결합마다 보낸
  것(“1,726 node temperatures, 300.0–319.0 K”), 받은 것(“3,334 triangle means (mean of 3
  nodes)”), 검사 결과(“Passed · max |received − sent| = 0 K”)를 보여 줍니다. Heat 1은 온도 지도를,
  Modes 1은 답인 n_eff 표를 먼저 보여 주고, 그 아래에 결합 입력의 지도인 코어의 온도와 굴절률(또는
  서버가 문서 값으로 계산한 변화 n − n₀ = (dn/dT)(T − T_ref))을 보여 줍니다. 모드 표는 광 애플리케이션과
  같은 열 | Mode | n_eff | Polarization | Loss (dB/cm) | A_eff (µm²) |([모드 표](#모드-표); 손실 머리글 둘째 줄이 *absorption only (closed window)*, 열린 경계 결과는 *absorption + leakage into the PML*)를 쓰고 행은 *Mode 1*, …이며, 표 아래
  문장은 순위 문장 “Modes are ranked by effective index.”와 모델이 요청한 모드 수 “This model asks
  for 2 modes: Modes 1 › Modes to find”(템플릿은 두 모드를 요청하므로 표에 TE-like와 TM-like 모드가 나옴)(그 설정으로 가는 링크, 편집 뒤에는 “This run asked for …”)를 보여 줍니다.
  n_eff 표에는 “n_eff without heater”와 “Δn_eff (coupled − without heater)”가 부호와 n_eff와 같은
  소수 8자리로 나옵니다(템플릿은 +0.00215086). 표 아래 문장이 기준을 밝힙니다: “without heater =
  Modes 1 alone with no temperature input: every material keeps n₀, its index at T_ref = 300 K”.
  이 열은 따로 푼 광 모델(실행 문서에서 결합, 반복, 열광학 키를 뺀 것을 키 정렬로 비교)이 보이는
  실행의 것과 같을 때 유효합니다. 아니면 “(other model)”로 표시하고 Δn_eff를 비우며,
  **Run Modes 1 alone**으로 새로 풉니다. 결과는 자기 실행을 밝히며 모델을 고쳐도 바뀌지 않습니다.
- **실행.** 실행은 광학과 같은 규칙과 문구로 최대 20개의 값을 보관하고, 그 맵은 16.8 MB 예산 안에서
  보관합니다([가열 실행 보관](#가열-실행-보관-값과-맵); H1 전에는 여섯 개). Results › Runs에
  “Run N · 이름 · 시각” 목록, **Run name**(Enter로 고정), **Unpin this run**이 있습니다. 고정한
  실행은 남고, 21번째 실행이 오면 고정하지 않은 가장 오래된 실행을 바꿉니다. 실행을 고르면 그 결과와
  최신 여부 줄이 보이며 모델은 바뀌지 않습니다. 20개가 모두 고정되면 Run이 먼저 하나를 풀라고 합니다.
  round 21부터 Run study는 광학 모델처럼 바로 시작합니다(round 19의 질문은 없어짐). 그 옆 줄이 한도가 내보낼 실행을
  밝힙니다: 실행 전 *If you run: drops Run 3 (run at 05:31 AM) · pin it to keep it*, 계산 중 *When this run finishes, Run 3
  (run at 05:31 AM) is dropped*, 그리고 **Pin Run 3**. 그 뒤 Messages는 *Run 7 complete. …*에 *Run 3 (run at 05:31 AM)
  was dropped*를 덧붙이고, 광학 규칙대로 **Keep Run 3, drop Run 4 (run at 05:40 AM) instead**를 둡니다(가열기 없는 풀이가
  끝나면 다시 밝힘). round 22(V4)부터 광학 모델처럼 Pin Run 3는 *Run 3 pinned. If you run: drops Run 4 (run at 05:40 AM) ·
  pin it to keep it*라고 말하고, 앞선 다른 실행이 모두 고정된 채 내보내면 *… was dropped; every other earlier run is pinned,
  so no other run can be dropped instead*로 읽힙니다. 가열기 없는 풀이는 실행이 아니므로 아무것도 내보내지 않습니다.
- **파일.** **File › Save**는 탭의 모든 모델을 [프로젝트 파일](#프로젝트-파일)에 씁니다.
  **File › Export › Model with runs (session file)…**은 이 모델과 실행, 실행 이름과 고정, 히터 없는 결과를 한 파일
  `<model-name>-session-YYYY-MM-DD-HHMM.json`에 씁니다(모델 이름을 소문자로, 다른 문자는 하이픈으로,
  최대 40자, 아니면 `multiphysics`). 형식은
  [다중물리 모델의 세션 파일](#다중물리-모델의-세션-파일버전-8)에 있습니다. 탭에 Optical waveguide 실행도
  있으면 그 메시지가 그 실행은 이 파일에 없다고 밝힙니다: “The 2 Optical waveguide runs of this tab are
  not in this file; File › Save keeps them with this model in one project file.” **File › Open…**은 이런
  파일, 광학 세션, 또는 모델 파일 하나만도 엽니다(“Opened model file …: it holds the model but no
  runs.”). **File › Export › Model file…**은 문서만 모델 이름을 딴 모델 파일로 씁니다. 바닥줄은 광학과 같은 문구를 씁니다: “Not saved to a file · kept for recovery in this
  browser”, “heated-silicon-waveguide-session-….json · downloaded 10:15”, “Opened …”, “Recovered from
  this browser”. 제목 표시줄은 [프로젝트](#프로젝트-파일)를 알립니다. 다른 모델 카드를 골라도 이 모델은
  프로젝트에 남습니다. 그러면 이 카드에 “In this project · N runs”가 나오고, 고르면 실행과 Undo까지 그대로
  다시 보이며 아무것도 묻지 않습니다. 파일이 프로젝트를 대신할 때 파일에 없는 실행이 있으면 먼저 묻습니다
  (“Replace … ? Heated silicon waveguide (3 runs) has runs in no file. Save project first to keep them.”).
  파일에 없는 실행 위로 이 모델을 브라우저에서 복원하면 “Leave this model? 3 runs are only in this tab and in
  browser recovery. Save session first to keep them in a file.”라고 묻고, 버튼은 **Cancel**, **Save session**,
  **Leave**입니다.
  그래픽 하단은 형상의 길이 단위를 밝힙니다(“Lengths in µm; …”). 연 파일은
  서버가 먼저 읽으므로 중복 키나 JSON이 아닌 글은 이름을 밝혀 거부합니다. 저장한 파일은
  숫자를 가장 짧은 꼴로 씁니다. 스윕은 검사하되 이 화면은 한 점만 실행합니다. 여러 점은 [별도 페이지](studio_sweep.md)에서 풉니다.

Studio는 이 문서를 `/api/multiphysics/*`(validate, run, 진행 이벤트, stop, result)로 실행하며
`simcase.multiphysics`의 평범한 사용자로 동작합니다. 화면의 n_eff는 같은 문서를 엔진으로 푼 값과
정확히 같습니다. CI는 이 모델을 실제 브라우저에서 조작하고
(`tools/studio_browser/studio_multiphysics_browser.mjs`, 세션 파일은
`studio_multiphysics_session_browser.mjs`),
`tests/simcase/test_studio_multiphysics.py`와 `studio_workspace_multiphysics.cjs`가 경로와 문구를
검사합니다. 한계: 2D 영역의 물리 가운데 여기서 편집하는 것은 열전달(`thermal.steady2d`)과 광
모드(`em.modes2d`)뿐이고, 전달은 Same mesh뿐이며, 다중물리 스윕은 [별도 페이지](studio_sweep.md)에서 풉니다. 형상 양식은
직사각형과 창만 고치고, 다른 도형은 파일에 쓴 대로 둡니다. 3D 성분 위의 모델은 다음 절에 있습니다.

### 3D 사슬: 전기전도 → 열 → 열응력

같은 페이지가 `3d` 성분 하나 위의 다중물리 문서도 실행합니다. 물리는 `electric.steady3d`, `thermal.steady3d`,
`mechanics.thermoelastic3d` 가운데 둘 또는 셋이고, 한 메시에서 결합합니다. 한 방향이거나
([3D 성분의 같은 사슬](multiphysics_document.md#3d-성분의-같은-사슬)), 온도가 전기전도로 되돌아갑니다(아래의
[반복](#반복이-있는-3d-사슬)). 함께 들어 있는
[두 벽 사이의 막대](../../../../../../examples/simcase/multiphysics_joule_thermoelastic_bar3d.json)를
**File › Open…**으로 열거나, **Model** 아래의 **Open the 3D chain template…**을 누릅니다. 템플릿은 이 페이지의
모델을 바꾸며, 그 모델에 실행이나 편집이 있으면 먼저 묻습니다. Run, 경로, 작업, 엔진 호출은 2D 모델의
것과 같습니다. Studio는 스스로 아무것도 풀지 않습니다. 실행 결과는 같은 문서에 대한 `simcase run`의
결과와 배열마다 비트 단위로 같고, 화면의 수는 그 결과에서 읽습니다. 그 결과에서 이끌어 낸 수는 셋이며
그렇게 이름 붙입니다. 벡터의 크기(저장된 각 행의 노름), 사면체의 중심(네 절점의 평균), 변형된 모양의
배율입니다.

**모델.** Graphics는 몸체를 보여 줍니다. 영역 상자, 층 스택의 층, 경계의 이름입니다(층 스택이면 `left`,
`right`, `bottom`, `top`, `z0`, `z1`). 다른 피처로 만든 형상은 그리지 않습니다. 이때 Graphics는 영역 상자만
점선으로 보여 주고, 그림이 형상이 아니라 상자라고 말합니다. 상자에는 경계 이름을 적지 않습니다. 물리마다의
설정은 상자의 여섯 면(`x0`부터 `z1`)과 파일에 적힌 이름을 늘어놓고, 형상에 상자의 면이 다 있지는 않을 수
있다고 말합니다. 메시에 없는 경계는 검사가 거절합니다. 피처도 배경 재료도 없는 상자에는 몸체가 없으며 같은
방식으로 그립니다. 배경 재료가 있고 피처가 없는 상자는 그 자체가 몸체이므로 여섯 면에 이름을 적습니다.

| 노드 | 설정에서 고치는 것 |
|---|---|
| Geometry 1 | 층 스택이면 영역, `z0`, 각 층의 두께와 재료. 다른 도형으로 만든 3D 형상은 파일에 쓴 대로 둡니다. |
| Materials | 문서 안 재료의 상수 가운데 모델의 유형이 읽는 것: 전기 전도도, 열전도도, 영률, 푸아송비, 선팽창 계수. 사슬의 유형은 라이브러리 물성을 읽지 않습니다. 검사가 `physmat:` 재료를 거절하며, 패널이 층에 문서의 재료를 주라고 말합니다. 목록이나 모델인 값은 파일에 쓴 대로 둡니다. |
| Mesh 1 | 요소 크기. 이 페이지가 실행하는 가장 큰 사슬도 사면체 수와 겉면 삼각형 수로 보여 주고, 더 큰 모델은 `simcase run`이 `mesh.element_count_limit`까지 받는다고 말합니다. |
| Electric conduction | 경계마다: 절연 또는 고정 전위. |
| Heat transfer | 경계마다: 단열, 고정 온도, 대류(계수와 주위 온도). 결합이 주지 않을 때의 열원 밀도. `thermal.steady3d`에는 열유속 조건이 없으며, 패널이 그렇게 말합니다. `radiation`, `natural_convection`, `enclosure_radiation`은 파일에 쓴 대로 둡니다. 이 페이지는 그것을 고치지도 지우지도 않으며, 그중 하나만 있는 경계는 *As written in the file*로 보입니다. |
| Thermal stress | 무응력 온도와, 경계마다의 지지: 자유, 고정, 롤러. |

**Add physics…**는 3D 모델에 세 유형을 보여 줍니다. 물리를 추가하면 Messages가 그것을 잇는 결합을
권합니다(**Add coupling…**). 그래서 파일을 손으로 쓰지 않고 사슬을 만듭니다. 검사가 거절한 값은 2D
모델에서처럼 그 항목에 보입니다.

**실행과 멈춤.** Study sequence는 물리가 풀리는 대로 보여 줍니다. **Stop run**은 풀고 있던 물리가 끝난 뒤
실행을 끝냅니다. 멈추기 전에 풀린 물리는 남아서 **Results › Stopped run · not complete** 아래에 보입니다.
이것은 목록의 실행이 아니고 저장되지 않으며, 다음 실행이 그 자리를 차지합니다. 마지막 물리를 푸는 동안
멈춤을 누르면 완전한 실행이 남습니다. 2D 모델의 멈춤은 전과 같이 아무것도 남기지 않습니다.

**결과.** 물리마다 한 페이지가 있고, **Coupling check**가 있습니다.

- *Colour by*로 장을 고릅니다. 전위, 전류 밀도, Joule 전력 밀도. 온도와 열유속. 변위, von Mises 응력,
  응력 성분 여섯. 벡터는 저장된 성분들과 "magnitude of the stored components"(저장된 각 행의 노름)로
  고를 수 있습니다.
- 그림은 메시의 겉면입니다. 절점마다의 값은 겉면 절점마다 그립니다. 사면체마다의 값은 겉면 삼각형을 그
  뒤 사면체의 값으로 칠합니다. 색은 저장된 값의 32비트 사본으로 그립니다. **Deformed shape**는 겉면을
  저장된 변위에 한 배율을 곱한 만큼 옮기며, 그 배율이 옆에 보입니다.
- 범례는 겉면에서의 범위이고, 그렇게 적혀 있습니다. 그림 아래 표는 몸체 전체의 가장 작은 값과 가장 큰
  값을, 그 절점이나 사면체, 형상의 단위로 쓴 자리와 함께 줍니다. 몸체 안쪽에 있는 극값에는 "inside the
  body: the picture of the surface does not show it"가 붙고, 이때 범례가 몸체 전체의 범위도 말합니다.
- 요약 줄은 엔진 요약의 수이며 일곱 자리로 보입니다. *What the engine assumed*에는 엔진의 알림이
  있습니다(예: 절연으로 둔 경계). 실행의 경고는 그 위에 보이고, 모델이 실행한 그대로인 동안 그 물리의
  설정에도 보입니다.
- 경고가 있는 실행은 첫 화면에서 그렇게 말합니다. 실행 제목 아래의 한 줄이 그 실행의 모든 페이지(Runs
  목록과 **Coupling check** 포함)에서 실행의 경고 수를 말하고, 경고가 있는 물리마다 그 페이지의 경고 수를
  적은 버튼이 있습니다. "Run 2 has 2 warnings · by physics: heat · 1 structure · 1"처럼 보입니다. 버튼은 그
  물리를 경고 자리에서 엽니다. 엔진은 문서의 경고(예: 보통 범위를 벗어난 값)를 그 값을 읽는 모든 물리의
  요약에 적습니다. 그것은 실행의 경고 하나이고, 그 물리들 각각의 페이지에서 세므로, 물리별 수를 더하면
  실행의 수보다 클 수 있습니다. Study sequence는 물리의 줄에 수를 적고 같은 버튼을 두며, 그 줄이 "Out of
  date"로 표시되면 적지 않습니다. 모델이 실행한 그대로인 동안 Messages는 실행의 경고를 하나씩, 그 경고가
  있는 물리와 함께 한 번만 늘어놓고, 검사가 이미 늘어놓은 경고는 다시 적지 않습니다. 실행이 끝났다는 말에도
  수가 들어갑니다("It has 2 warnings (by physics: heat · 1, structure · 1)."). 멈춘 실행은 자기 페이지에 그
  줄이 있고, 모델이 그 실행이 푼 그대로인 동안 Messages가 그 경고도 늘어놓습니다. 경고가 없는 실행에는 이
  가운데 아무것도 생기지 않습니다.
- **Coupling check**는 결합마다 넘긴 것을 보여 줍니다. Joule 열은 전체 전력으로, 전기 요약의
  `balance.joule_power`와 열 요약의 `generated_heat_rate`에서 읽습니다. 온도는 양쪽의 범위입니다. 수마다
  모든 자리를 보이고, 읽어 온 물리와 요약 키를 함께 적습니다. 그 옆에는 엔진의 기록이 있습니다. 보낸
  것과 받은 것의 가장 큰 차이와 보존 잔차입니다.

실행 뒤에 모델을 고치면 실행에 표시가 붙습니다. Results의 줄이 "the model changed since this run; this
result is unchanged"라고 말하고, Study sequence는 입력이 바뀐 물리마다 "Out of date"라고 적습니다.

**파일.** **File › Save**는 사슬 실행을 모델의 세션 파일에, 아래에 적은 버전으로 저장합니다(새 버전은
없습니다). 맵이 있는 실행은 겉면과, 장마다 그 위의 값을 base64 float32로, 두 범위를 float64로
저장합니다. 맵이 없는 실행은 범위, 요약, 결합 기록을 남깁니다. 읽을 때 Studio는 맵마다 겉면 절점이나
삼각형 하나에 값이 하나씩 있는지, 저장된 가장 작은 값과 가장 큰 값이 겉면 범위의 두 끝인지 검사하고,
아니면 파일을 문장으로 거절합니다("Run 1's heat temperature range does not equal the smallest and largest
of its stored values."). 공개된 OpenPhysics 0.0.2는 사슬 실행이 든 파일을 읽지 않고, 열려 있던 것을
그대로 둡니다. 맵이 있는 실행에는 "Run 1's stored maps are not well formed: node_coordinates must be N × 2
finite numbers."라고 말하고, 맵이 없는 실행에는 "Run 1's model does not pass today's check: physics.dc.type:
"electric.steady3d" is not one of the physics types this release reads: …"라고 말합니다. 모델만 있고 실행이
없는 파일은 거기서, 실행하지 않는 모델로 열립니다.

**이 페이지가 실행하지 않는 것.** 풀기 전에, 할 일과 함께 말합니다. 서버가 3D 모델의 실행을 거절하면
Messages가 "No problems: the model passes the check." 대신 그 거절을 보여 줍니다. 모델을 고치거나 실행을
다시 누를 때까지입니다. 다른 두 실행이 도는 중이라 시작하지 못한 실행은 알림 줄에만 말합니다. 모델의 문제가
아니기 때문입니다.

- 사슬 유형 옆에 다른 유형이 있을 때: "Studio runs a 3D multiphysics model whose physics are
  electric.steady3d, thermal.steady3d and mechanics.thermoelastic3d; this model also has …. Give every physics
  one of the three types, or remove the others, to run it here."
- 사면체가 417,792개를 넘을 때: "This model has … tetrahedra. Studio's multiphysics page runs a 3D chain of
  up to 417,792. Use a larger mesh.element_size, or run it with simcase run." 층 스택은 풀기 전에 셉니다. 다른
  형상은 그때 추정값만 있습니다. 추정값이 한도를 넘으면 추정값으로 거절하고("about … tetrahedra (an
  estimate)"), 한도 아래면 첫 물리가 만든 메시를 셉니다. 그때 한도를 넘으면 거기서 거절하며, 아무것도 남기지
  않고 다음 물리를 시작하지 않습니다. 엔진 자체의 메시 한도(`mesh.element_count_limit`, 문서에 없으면
  600,000)를 넘는 모델은 엔진의 문장으로 거절합니다. 그 문장은 `simcase run`에 맞는 말이고, 페이지가 자기
  한도를 덧붙입니다. "Studio's multiphysics page runs a 3D chain of up to 417,792 tetrahedra whatever
  mesh.element_count_limit is: raising it helps simcase run, not a run on this page." 메시를 거절한 한도가 이
  페이지의 한도보다 클 때 덧붙입니다. 실행할 때(첫 물리가 만든 메시가 그 한도를 넘을 때도), 그리고 곡면이 있는
  형상은 검사가 이미 세므로 검사에서도 덧붙입니다. 문서의 한도가 이 페이지의 한도 이하이면 엔진의 문장만 보여
  줍니다. 한도를 올리면 여기서 실행될 수도 있기 때문입니다.
- 겉면 삼각형이 28,000개를 넘을 때: "The surface of this model's mesh has … triangles. Studio's multiphysics
  page draws a 3D chain of up to 28,000. Use a larger mesh.element_size, or run it with simcase run." 응답은
  겉면에 따라 커지며 겉면 삼각형 하나에 약 132바이트입니다. 그래서 얇고 넓은 몸체는 사면체 한도보다 훨씬
  아래에서 이 한도에 닿습니다. 첫 물리가 메시를 만들었을 때 알 수 있으며, 그 실행의 것은 아무것도 남기지
  않습니다.
- 엔진이 사슬에 대해 거절하는 것은 그 항목에 보입니다. 3D 성분의 물리 옆에 있는 2D 영역의 물리, 과도
  유형, 다른 3D 유형, 온도를 주는 연결이 없는데 온도를 따르는 전도도, 스윕입니다.
- 3D 물리 하나만 있으면 사슬이 아니며, 이 페이지는 실행하지 않습니다. "This workspace does not run
  electric.steady3d documents. Run it with simcase run." `thermal.steady3d`나 `mechanics.thermoelastic3d`
  물리 하나는 [3D 페이지](studio_3d.md)가 실행하고, `electric.steady3d` 하나는 `simcase run`으로만 실행합니다.

**크기와 시간.** 모델 넷을 Studio 자체의 경로를 거쳐 한 기계에서 쟀습니다. 코어 4개, BLAS 스레드 1개,
소프트웨어로 그리는 Chromium입니다. 셋은 함께 들어 있는 막대를 요소 크기 1.25, 0.625, 0.3 mm로 한 것이고,
절점 50,316개짜리는 높이를 3.9 mm로 만든 막대를 0.36 mm로 한 것입니다. 그 기계의 값입니다.

| 모델 | 절점 | 사면체 | 실행, 세 번 | 응답 | 서버 메모리, 최대 | 첫 그림 | 저장된 실행 |
|---|---:|---:|---|---:|---:|---:|---:|
| 그대로, 1.25 mm | 1,405 | 6,144 | 0.45~0.66 s | 0.21 MB | 213 MiB | 0.11 s | 0.21 MB |
| 0.625 mm | 9,657 | 49,152 | 2.98~3.44 s | 0.76 MB | 520 MiB | 0.16 s | 0.76 MB |
| 높이 3.9 mm, 0.36 mm | 50,316 | 270,336 | 19.5~25.4 s(다섯 번) | 2.71 MB | 1,006 MiB | 0.30 s | 2.71 MB |
| 0.3 mm | 75,474 | 417,792 | 47.6~50.7 s | 3.02 MB | 1,139 MiB | 0.34 s | 3.02 MB |

사면체 417,792개라는 한도는, 해 본 크기 가운데 세 번 중 가장 느린 실행이 60 s 안에 든 가장 큰 크기입니다.
그 기계에서 잰 값이며 모델의 성질이 아닙니다. 응답에는 부피가 아니라 겉면이 들어 있어서 겉면에 따라
커집니다. 실행이 끝나면 서버는 응답만 남기고 엔진의 것은 아무것도 남기지 않습니다. 끝난 실행의 응답은
많아야 열 개를 둡니다. 실행이 시작될 때 마지막 여덟 개만 남기고 버리며, 한 번에 둘까지 실행할 수 있기
때문입니다. 절점 50,316개로 열 번 이어 실행한 뒤에도 서버 메모리는 400 MiB 근처에 머물렀습니다. 겉면 삼각형
28,000개라는 한도는 응답을 4 MiB 아래로 둡니다. 겉면 삼각형이 27,192개(사면체 39,843개)인 한 층짜리 판의
응답이 3.42 MiB였습니다. 탭은 실행의
맵을 [가열 실행 보관](#가열-실행-보관-값과-맵)에 적은 한도 안에서 둡니다. 맵을 내려놓은 실행은
범위와 수를 보여 줍니다. **Recompute**는 실행의 저장된 모델을 다시 풀고, 수가 저장된 것과 같을 때 맵을 다시
가져옵니다. 견주는 수는 모든 장의 두 극값, 넘긴 합과 범위, 화면에 보이는 요약 수(반올림 잡음인 불균형과
잔차는 빼고), 결합 기록입니다.

`tests/simcase/test_studio_multiphysics_chain3d.py`는 경로를 `simcase.run`과 견주고,
`test_studio_multiphysics_chain3d_page.py`는 서버의 응답을 이 페이지의 모듈에 넣어 보여 주고 그리는 것을 엔진의
배열과 견주며, `studio_multiphysics_chain3d.cjs`는 이 페이지의 모듈과 세션 읽기를 검사합니다.
`tools/studio_browser/multiphysics_chain3d_browser.mjs`는 Chromium에서 1440 × 900과 390 × 844로 이 페이지를
걸으며, 일부는 키보드로 합니다. 화면의 수와 색을 응답과 견주고, 세션을 저장했다가 다시 엽니다. 이 걷기는
로컬 검사이며 CI에서 돌지 않습니다. 한계: 형상 양식은 층 스택만 고칩니다. 그림은 겉면만 보이며 몸체를
자른 단면은 없습니다. 세 유형만, 한 메시에서입니다.

#### 반복이 있는 3D 사슬

전기 전도도가 온도를 따르는 사슬도 이 페이지에서 실행합니다
([문서](multiphysics_document.md#온도를-따르는-전도도)). `heat.temperature`가 `dc.temperature`로 되돌아가고, Study의 반복 단계가
온도가 자리 잡을 때까지 둘을 번갈아 풉니다. 열응력은 그 뒤에 한 번 풉니다. 전기 항목의 온도 입력과 그것을 연결하라는
제안은 재료에 그런 전도도가 있을 때만 보입니다. 상수 전도도의 사슬은 전과 같이 보입니다. 결과는 다른 사슬처럼
`simcase run`의 결과입니다. 줄 발열 결합이 없으면 온도는 한 방향으로 전기전도에 들어갑니다. 열을 먼저 풀고, 반복은 없습니다.

- **비용.** 반복 한 번마다 전기전도와 열을 한 번씩 더 풀므로 큰 모델은 몇 분이 걸립니다. 사면체 한도는 같고, 넘는
  메시는 첫 반복 전에 거절합니다. 반복 단계와 메시의 설정이 실행 전에 이것을 말합니다.
- **도는 동안** Study sequence는 마지막 반복과 그 가장 큰 변화를 보여 줍니다. "Iteration 5 of up to 60 · max |Δ|
  2.16 K"처럼 보입니다.
- **Stop run**을 누르면 곧바로 답하고, 풀고 있던 반복이 끝나면 실행이 끝납니다. 자리 잡지 않은 반복은 결과가
  아니므로 아무것도 남기지 않습니다. 그 반복에서 자리를 잡으면 풀린 것이 남습니다. 열응력을 푸는 동안 멈추면 전기전도와 열이 반복의 기록과 함께 남습니다.
- **Coupling check**에는 되돌아간 온도의 줄이 있습니다. 두 범위는 허용값만큼까지 다를 수 있습니다. 받은 쪽은 마지막
  전기 풀이가 쓴 온도인 배열 `evaluation_temperature`이고, 보낸 쪽은 그다음에 열이 준 온도입니다. 표 아래에는 반복
  횟수, 허용값, 완화, 반복마다의 변화가 있습니다. 마지막 변화는 답의 오차가 아닙니다. 정상 상태가 끝나는 전압
  가까이에서는 답이 정상 상태에서 그 몇 배만큼 떨어져 있을 수 있습니다.
- **실패한 반복**은 결과를 남기지 않고, Messages가 `simcase run`과 같은 엔진의 문장을 보여 줍니다. 그 아래에 이
  페이지에서 바꿀 수 있는 곳으로 가는 버튼이 있습니다. 반복 단계의 완화, 반복 한도, 허용값과, 전기전도의 시작 온도,
  전위입니다. 전도도 모델과 그 `valid.temperature`는 모델 파일에서만 바꿉니다.
- **Recompute**는 반복 횟수를 정확히, 반복마다의 변화를 1e-9 K 안에서 견줍니다. 300 K 근처 온도의 반올림 크기입니다.

| 모델(0.2 V, 온도 계수 0.004 1/K) | 사면체 | 첫 반복 | 그다음 반복마다 | 반복 | 실행 전체 | 서버 메모리, 최대 | 응답 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 막대, 0.625 mm | 49,152 | 1.4 s | 0.9 s | 25 | 26 s | 485 MiB | 0.75 MiB |
| 막대, 0.3 mm | 417,792 | 11.7 s | 평균 10.3 s, 최대 12.3 s | 25 | 297 s | 1,089 MiB | 2.99 MiB |

코어 4개, BLAS 스레드 1개인 기계에서 한 번씩 잰 값입니다. 사면체 417,792개에서 누른 Stop은 9.5 s 뒤에 실행을 끝냈습니다.
`tests/simcase/test_studio_multiphysics_feedback3d.py`는 경로와 화면의 말을 `simcase.run`과 견주고,
`tools/studio_browser/multiphysics_feedback3d_browser.mjs`는 Chromium에서 두 크기로 페이지를 걷는 로컬 검사입니다.
한계: 이 페이지에는 전도도 모델을 고치는 양식이 없고, 스윕은 [별도 페이지](studio_sweep.md)에서 풉니다.

### 다중물리 모델의 세션 파일(버전 8)

다중물리 모델은 **버전 8** 세션 파일로 저장합니다. 광학 세션은 여전히 버전 7로, 이전과 바이트 단위까지
같게 쓰므로 이전 Studio와 나눈 파일도 그곳에서 계속 열립니다. 이 절이 형식의 공개 명세입니다.

```json
{"format": "openphysics-studio-session", "version": 8, "application": "multiphysics",
 "document": {"openphysics": "0.3/multiphysics.1", "name": "Heated silicon waveguide", "...": "..."},
 "runs": [{"job": "mp-3f2a9c1d7e4b", "number": 1, "label": "Heater 10 mW", "pinned": true,
           "completedAt": "2026-11-22T10:15:03.120Z", "serverVersion": "0.0.2",
           "document": {"...": "이 실행이 푼 문서"}, "events": [{"event": "physics_started", "physics": "heat1"}],
           "maps": "kept", "result": {"result": "multiphysics-run-v1", "...": "..."}, "digest": "sha256:9c1e…"}],
 "baselines": {"modes1": {"job": "mp-77a01b2c3d4e", "completedAt": "…", "document": {"...": "Modes 1 단독"},
                          "result": {"type": "em.modes2d", "effective_index": {"unit": "1", "values": [[2.443499265702046]]}, "...": "..."},
                          "digest": "sha256:41d0…"}},
 "selected": "mp-3f2a9c1d7e4b",
 "view": {"page": "Results", "selection": "results:modes1", "index_map": "change", "baseline_option": true}}
```

- `application`은 필수이며 버전 8에서 값은 `"multiphysics"` 하나뿐입니다. `document`는 지금의
  모델이며(어느 실행과도 다를 수 있음) File › Export › Model file이 쓰는 그대로 씁니다.
- `runs`는 완료 순서대로 최대 여섯 실행입니다([버전 15](#다중물리-모델의-세션-파일버전-15)는 최대 20). `job`은 서버의 작업 식별자(`mp-`와 16진수 12자리),
  `number`는 화면의 “Run N”이며(다음 실행은 저장된 가장 큰 번호 다음), `label`과 `pinned`는 광학
  규칙(최대 80자, 제어 문자 없음)을 따릅니다. `document`는 그 실행이 푼 문서이고, 그 뒤 모델이
  바뀌었는지는 화면과 같이 키를 정렬해 지금 모델과 비교해 정합니다. `events`는 실행의 진행 이벤트
  (Study 하단 줄)입니다. `result`는 `/api/multiphysics/jobs/{job}/result`의 응답 그대로입니다
  (`multiphysics-run-v1`; 이 화면에서 실행한 물리 하나의 `"0.3"` 모델은 그 종류의 응답, 예를 들어
  `em-modes2d-p1-node-centroid-v2`). 풀이 순서, 물리별 결과, 결합 기록, 잔차를 포함한 반복 단계,
  공유 메시(m 단위 `node_coordinates`, `triangles`, `regions`, `region_names`), 절점별 열 온도(K),
  광 모드의 `effective_index`와 삼각형별 결합 `temperature`(K), `refractive_index.n`,
  `refractive_index.k`(손실이 없으면 null), `index_change`(열광학 모델이 없는 재료가 있으면 null)를
  담습니다. 모드 장은 응답에도 파일에도 없습니다.
- `maps`는 `"kept"` 또는 `"not kept"`입니다. 맵을 보관하지 않은 실행은 `counts`
  (`{"nodes": N, "triangles": M}`)를 가지며 `result`에 `mesh`와 절점·삼각형별 값이 없습니다. 풀이
  순서, 결합 기록, 잔차를 포함한 반복 단계, `effective_index`, 열 범위와 요약은 남습니다. 화면에는
  “Maps not kept in this file: n_eff, the coupling check and the iteration history are.”로 나오고
  실행 목록에는 “values only”가 붙습니다.
- [3D 사슬](#3d-사슬-전기전도--열--열응력)의 실행은 같은 기록이며, `result`가 사슬의 응답입니다. 그 `mesh`는
  메시의 겉면입니다. `dimension` 3, `unit` `"m"`, `counts`(메시 전체의 `nodes`와 `tetrahedra`,
  `surface_nodes`, `surface_triangles`), `positions`(리틀 엔디언 float32의 base64, 겉면 절점마다 셋),
  `triangles`(각각 겉면 절점 셋), `regions`와 `region_names`(삼각형마다 그 뒤 사면체의 영역),
  `boundaries`(`names`와, 삼각형마다 그 이름의 색인 또는 -1). 물리마다 `type`, 엔진의 `summary`, `fields`가
  있습니다. 장에는 `name`, `component`(null, 저장된 성분, 또는 `"magnitude"`), `unit`, `location`(`"node"`
  또는 `"element"`), `values`(base64 float32, 겉면 절점이나 겉면 삼각형마다 하나), `surface`(`min`과 `max`,
  겉면에서의 float64 범위), `volume`(`min`과 `max`, 각각 float64 `value`, 그 `index`, m 단위의 `position`,
  `on_surface`)이 있습니다. `handed_over`는 Coupling check가 보여 주는 것을 담습니다. 맵을 보관하지 않은
  사슬 실행은 `counts`에 `nodes`, `triangles`(겉면 삼각형), `tetrahedra`가 있고 `mesh`와 `values`가
  없습니다. 읽을 때 보관한 맵을 검사합니다. 개수, 겉면 절점마다 유한한 수 셋인 `positions`, 겉면 절점 안에
  있고 영역과 경계가 있는 삼각형, 겉면 절점이나 삼각형마다 유한한 값 하나씩인 장, 저장된 가장 작은 값과 가장
  큰 값이 겉면 범위의 float32와 같은지, 그 범위가 두 극값 안에 있는지입니다.
- `baselines`는 광 물리마다 히터 없는 결과를 최대 하나 담습니다: 푼 비결합 문서와 그 응답의 모드
  부분입니다. 실행과의 연결은 저장된 키가 아니라 열 때 내용으로 정합니다(실행 문서에서 결합, 반복,
  열광학 키를 뺀 것을 키를 정렬해 비교). 파일의 어느 실행에도, 모델에도 속하지 않는 기준 결과가
  있으면 파일을 거부합니다.
- `selected`는 Results에 보이는 실행(또는 null)이고, `view`는 페이지(`Model`, `Connections`,
  `Results`), 고른 트리 항목, 굴절률 맵(`index` 또는 `change`), “Also solve without heater” 선택입니다.
  실행 취소 기록, 비교, 실패하거나 멈춘 실행, 제공자 목록은 저장하지 않습니다.
- **숫자.** 모든 숫자는 JavaScript `JSON.stringify`가 쓰는 가장 짧은 왕복 꼴(ECMAScript
  Number::toString)의 JSON입니다. 단 음의 0은 음의 0으로 다시 읽히도록 `-0.0`으로 씁니다. NaN과
  무한대는 쓰지 않으며 읽을 때 거부합니다. 정수는 정수로 남습니다. 저장한 모든 값은 비트 단위로
  그대로 돌아옵니다.
- **다이제스트.** 실행과 기준 결과마다 `"digest": "sha256:<hex>"`가 있습니다. `digest`를 뺀 기록을
  모든 객체의 키를 정렬하고 같은 숫자 규칙으로 쓴 JSON의 SHA-256입니다. 잘리거나 손상되거나 손으로
  고친 파일을 알아냅니다. 인증은 아닙니다: 파일을 고치는 사람은 다시 계산할 수 있으므로, 연 결과는
  “Loaded from file, not recomputed. Results match the file's checksum.”으로 표시하고, 그 문장의 title
  텍스트가 *The checksum detects a damaged or hand-edited file; it does not show who made the file:
  whoever edits a file can recompute it.*이라고 알려 줍니다. 복구한 결과는 “Recovered from this browser, not recomputed.”입니다. 광학 세션 파일에는
  다이제스트가 없으므로 연 결과는 “Loaded from file, not recomputed. Studio checks that the file is
  well formed, not who made it.”으로 표시합니다.
- **크기.** 파일은 최대 16 MiB이며 읽기 전에 검사하고, 그 안의 문서는 각각 최대 1 MiB입니다. Save
  session은 파일이 맞으면 모든 실행을 맵과 함께 씁니다(템플릿 메시 실행 여섯 개는 약 2.5 MB). 실행
  보관부터 탭은 맵을 16.8 MB 예산 안에서 보관하므로([가열 실행 보관](#가열-실행-보관-값과-맵)) Save는 탭을 그대로
  씁니다. 파일보다 많이 담은 탭(고른 실행 하나가 예산을 넘거나, 마지막 도착 뒤 입력이 16 KiB 넘게 커진 경우)만
  아직 질문에 닿습니다. 맞지 않으면 아무것도 쓰지 않고 크기를 밝혀 묻습니다: “Session is 22 MB; the limit is 16 MiB. Keep the
  maps of the selected and pinned runs only? …”. **Keep maps for selected and pinned runs**는 나머지를
  `"maps": "not kept"`로 쓰고, **Cancel**은 아무것도 쓰지 않습니다. 고른 실행과 고정한 실행만으로도
  한도를 넘으면 Save session은 거부하고 그 실행을 밝힙니다(“Run 3 alone is 18 MB, over the 16 MiB
  session limit. Unpin it or keep it in a smaller-mesh model.”). 맵을 말없이 버리지 않습니다.

**열기.** 결과는 다시 계산하지 않고 파일에서 읽습니다. 알림은 “Opened … Its results were read from the
file, not recomputed; input undo starts here.”이고, 실행에는 “from file”(또는 “recovered”)이 붙으며,
열기는 어떤 실행도 시작하지 않습니다. 모든 검사는 탭의 무엇이든 바꾸기 전에 돌고, 하나라도 실패하면
검사를 밝힌 메시지로 파일 전체를 거부하며 모델, 실행, 실행 취소는 그대로입니다:

- 크기와 JSON(맨 앞의 바이트 순서 표시는 지움), 실행 최대 여섯(버전 15는 20), 고유한 작업 식별자와 실행 번호, 올바른
  이름·고정·시각·서버 버전, 저장된 실행인 `selected`, 작업공간이 제공하는 화면 상태;
- 실행마다 결과와 문서: 물리 이름과 종류, 서버가 문서에서 끌어내는 풀이 순서, 같은 `from`, `to`,
  `transfer`의 결합(Same mesh는 일치하는 메시와 차이 0), `study.loops`의 반복 단계(각각 수렴, 반복
  횟수보다 하나 적은 잔차, 마지막 잔차는 허용오차 이하);
- 맵을 보관한 실행: 유한한 N × 2 `node_coordinates`, [0, N)의 정수로 된 M × 3 `triangles`, 영역을
  가리키는 정수 M개의 `regions`, 유한한 값 N개의 절점 온도, 유한한 값 M개의 삼각형별 맵, 유한한
  `effective_index`, 저장된 온도의 최솟값·최댓값과 정확히 같은 열 범위, 각 삼각형 세 절점 온도의
  평균과 상대 1e-12 안에서 같은 결합 온도;
- 모든 실행과 기준 결과의 다이제스트(“Run 2 changed after it was saved (its check value does not
  match).”);
- 모든 실행과 기준 문서를 `simcase validate` 규칙으로 서버가 검사(“Run 2's model does not pass
  today's check: …”), Studio가 실행하는 문서인지, 그리고 지금 모델은 File › Open이 모델 파일을 읽듯이 읽음(그
  문제는 Messages에 나옴). 서버가 없으면 파일을 열지 않습니다.

17보다 큰 버전은 이름을 밝혀 거부합니다(“This session file is version 18, newer than this Studio reads
(versions 6–17). Open it in a newer Studio.”. 버전 9~14와 16은 [광학 세션](#광학-세션-파일버전-9), 버전 15는 실행이
여섯 개보다 많은 다중물리 세션, 버전 17은 [압축 맵](#다중물리-모델의-세션-파일버전-17)을 가진 다중물리 세션이며, 버전 9 아래의 버전 8 구성은 처음 만난 모르는 키로 거부합니다). 다른 `application`(“This session file holds a “…” model,
which this Studio does not read.”), 다른 결과(“Run 2 was saved as result “multiphysics-run-v2”, which
this Studio does not read.”), 다른 문서 봉투(서버 읽기기의 거부를 실행 이름과 함께)도 마찬가지입니다.
물리 하나인 정상 열 모델의 실행은 열 경로가 내는 결과로 열립니다: `thermal.steady2d-result-v3`, `-v4`,
`thermal.steady2d-regions-result-v2`, 그리고 비어 있지 않은 `radiation`이나 `natural_convection`이 있는 모델이면
`thermal.steady2d-result-v5`와 `thermal.steady2d-regions-result-v3`입니다. 결과가 모델의 키와 맞지 않는 실행은
거부합니다(“Run 1's result “thermal.steady2d-regions-result-v3” does not match its model: the model gives no
radiation or natural convection.”).
버전 6과 7 세션 파일은 이전처럼 열리고, 버전 1–5는 이전의 거부를 유지합니다. 버전 8 이전의 Studio는
버전 8 파일이나 복구 기록을 “Unsupported session format or run count.”로 거부하고 작업공간을
유지하므로, 다중물리 세션에는 이 Studio 이상이 필요합니다.

**브라우저 복구**는 다중물리 모델을 광학 세션과 같은 저장소에 같은 한도로 보관합니다(최신 하나와 이전
세 개, 각각 최대 16 MiB, 변경 0.7초 뒤 기록, 탭 사이 충돌 규칙). 모델에 실행이 있거나 연 뒤 편집했을
때부터 Save session이 쓸 글(버전 8, 실행이 여섯 개보다 많으면 15)로 기록합니다. 실행 보관부터 복구는 탭을
그대로 담습니다. 16 MiB를 넘으면(파일보다 많이 담은 탭) 대화 상자 없이 실행 보관의 순서대로, 곧 고른 실행의 맵,
그다음 고정한 실행과 나머지 실행의 맵을 최신부터 맞는 만큼 두고(H1 전에는 고른 실행과 고정한 실행의 맵만), 표시는 “kept for recovery in this browser without the maps of 2 runs · File › Save
keeps them”입니다. 그래도 한도를 넘으면 새로 쓰지 않고(“browser recovery unavailable: session over 16
MiB · File › Save keeps your work”) 이전 기록이 남습니다. **Restore last session from this browser**, **Restore earlier session from this
browser · Heated silicon waveguide · 3 runs · Run 1, Run 2, Run 3 · 시각**(Workspace tools)과 Library의
**Continue where you left off**에서 가열 기록을 복원하는 것은 Open session과 같은 검사를 합니다. 저장했던 세션 파일이나
연 세션 파일과 같았던 기록을 복구하면 광학 기록처럼 *Recovered from this browser · same as file …json*으로
읽힙니다. 방금 연 템플릿은 첫 편집, 실행, 저장 전까지 *New model · not saved*로 읽힙니다. 프로젝트에 프로젝트 파일이
있고 다른 모델도 있으면 가열 모델의 상태 표시줄은 제목 표시줄의 말로 프로젝트 안의 모델에 대해 말하므로 둘이 서로 어긋나지
않습니다(round 18; 제목은 *waveguide-AB · waveguide-AB.json · changed since opened*인데 상태 표시줄은 *New model · not
saved*였음): 파일의 모델 목록에 없으면 *Heated silicon waveguide · in project waveguide-AB.json · not saved since it
joined*, 아니면 *… · in project heater-study.json · saved 13:15* 또는 *… · changed since saved 13:15*이며 제목 표시줄의
브라우저 복구 말이 붙습니다.

모듈 검사는 `tests/simcase/studio_workspace_multiphysics_session.cjs`에 있습니다(버전 8 이전 Studio가
쓴 버전 6, 7 광학 파일이 `tests/simcase/studio_session_fixtures/`에 있고, 이전처럼 열리며 바이트
단위로 같게 쓰임). `tests/simcase/test_studio_multiphysics_session.py`는 Python hashlib과 자체 쓰기기로
다이제스트를 다시 계산합니다. 브라우저 검사는 템플릿, 0.12 µm 메시, 실행 두 개 세션을 저장·열기·다시
저장하고(두 번째 파일은 바이트 단위로 같고, 모든 배열은 서버 응답과 Float64로 같음), 0.08 µm 메시 실행
여섯 개로 16.8 MB 예산과 Recompute Run 1's maps를, 실행 20개와 21번째 실행의 내보내기를, 거부와 브라우저
복구를 검사합니다. 버전 8에 없는 것: 광학과 다중물리 실행을 섞은
세션, 실행 사이의 메시 공유, 파일에서 실행 추가, 결합 실행의 모드 장.

### 가열 실행 보관: 값과 맵

실행 보관의 H1 조각(설계 *Keeping more runs* 7절)부터 가열 모델은 실행 최대 20개의 **값**을 보관하고, 그
**맵**은 광학 모델의 필드와 같은 예산([실행 보관](#실행-보관-값과-필드)) 안에서 보관합니다. 예산은 16 MiB 세션에서
입력 몫 16 KiB를 뺀 16,760,832바이트이며 16.8 MB라고 말합니다. 탭, File › Save, Export › Model with runs,
프로젝트 파일의 항목, 브라우저 복구가 같은 맵을 담습니다.

- **값.** n_eff, 결합 검사, 반복 이력, 절점·삼각형 개수입니다. 모든 실행이 보관합니다. 맵 없는 실행은 파일에서
  약 20 kB(템플릿과 그 고운 메시), 가열 슬래브 예제는 14 kB이며, 그런 실행 20개는 약 0.4 MB입니다.
- **맵.** 메시, 절점마다의 열 온도, 삼각형마다의 결합 입력(온도, n, k, n − n₀)으로, 열 페이지와 모드 페이지의
  맵이 그리는 것입니다. 맵 없는 실행은 [버전 8](#다중물리-모델의-세션-파일버전-8)의 기록대로 `"maps": "not kept"`와
  개수로 씁니다.
- **언제 맵을 놓는가.** 맵이 도착할 때만: 새 결과, 재계산, File › Open, Open project, Restore, 그리고
  **Keep Run N, drop … instead**로 돌아오는 실행입니다. 실행 고르기, 고정, 고정 풀기, 이름 짓기, 히터 없는 풀이,
  Show Run N은 맵을 놓지 않습니다.
- **순서.** 보관하는 맵은 고른 실행의 것, 방금 맵이 도착한 실행의 것(고른 실행이 아닌 재계산이나 되돌린 실행),
  고정한 실행의 것(최신부터), 나머지 실행의 것(최신부터) 순으로, 세션이 예산 안에 있는 동안 더합니다. 맞지 않는
  맵은 건너뛰고 다음으로 오래된 실행을 봅니다. 고른 실행은 혼자 예산을 넘어도 맵을 둡니다. 그러면 Save는 전처럼
  거부합니다(*Run 3 alone is 18 MB, over the 16 MiB session limit. …*).
- **문구**는 광학 문구에서 *fields*를 *maps*로, 실행 이름을 가열 모델의 것으로 바꾼 것입니다. **Run study** 옆에서는
  같은 형상·메시·재료·물리·결합인 최신 실행의 맵 크기로 *If you run: Run 3 (run at 14:02) keeps its values, not its
  maps*와 **Pin Run 3**을, 그런 실행이 없으면 남은 자리가 보관 중인 가장 작은 맵보다 작을 때 *If you run: older
  runs' maps may not be kept (16.8 MB limit) · pin a run to keep its maps first*를 보입니다. 계산 중에는 *When this
  run finishes, Run 3 (run at 14:02) keeps its values, not its maps*, 결과 뒤에는 *Run 3 (run at 14:02) keeps its
  values; its maps were not kept (16.8 MB limit).*와 **Recompute Run 3's maps**, 그리고 고정하지 않고 고르지 않은 다른
  실행의 맵이 그만큼 크면 **Keep Run 3's maps, not Run 4's (run at 14:05)**(*Run 3's maps are back; Run 4 (run at
  14:05) keeps its values, not its maps.*)입니다. 고정한 실행의 맵이 빠지면 *Run 2 (pinned) keeps its values; its maps
  were not kept: the selected and pinned runs' maps are 17.4 MB, over the 16.8 MB limit. Unpin a run to keep the newer
  maps first.*입니다. 트리는 *Runs · 9 of 20*, 실행 목록은 *· values only*, 실행 목록 아래 안내는 *Up to 20 runs are
  kept with their values. Maps are kept up to 16.8 MB. When a result or a recompute arrives, Studio keeps the selected
  run's maps first, then pinned runs', then the newest. Selecting a run does not bring its maps back; Recompute does.
  Pinned runs stay; when a 21st run arrives, the oldest unpinned run is replaced. File › Save keeps every run in one
  file.*입니다.
- **맵 없는 실행.** Results는 n_eff 표와, 저장된 개수와 범위로 된 결합 검사를 보이고, 맵 자리에 *Run 4's maps are
  not kept; its n_eff, coupling check and iteration history are kept. Maps are kept up to 16.8 MB. …*(맵 없이 파일에서
  읽은 실행은 *Maps not kept in this file: n_eff, the coupling check and the iteration history are.*)와 **Recompute
  Run 4's maps**를, 이 탭에서 계산한 실행이면 *· about 10 s*도 보입니다. 그런 실행의 *No need to run*은 *No need to
  run: Run 4 already has these values; its maps are not kept. Run study adds a copy with the same values*이며
  **Show Run 4**와 **Recompute Run 4's maps**가 붙습니다.
- **Recompute Run N's maps**는 실행이 푼 문서를 같은 실행 요청으로 보냅니다. 새 실행이 아닙니다: 번호를 받지 않고
  목록에 들어가지 않으며 모델, Undo, 고른 실행, 히터 없는 결과를 그대로 둡니다. 도크와 상태 표시는 *Recomputing Run
  4's maps · about 10 s*이고 **Stop run**이 동작합니다(*Recompute of Run 4's maps stopped; Run 4 is unchanged.*).
  절점·삼각형 개수가 같아야 하고, 모든 모드의 n_eff(실수부와 허수부), 열 물리마다의 온도 범위, 결합마다의 max
  |received − sent|와 보존 잔차, 반복 단계마다의 잔차가 상대 1e-12(1e-3 미만은 절대 1e-15) 안에서 같아야 하며, 메시
  검사와 반복 횟수는 정확히 같아야 합니다. 맞으면 맵을 같은 실행에 붙이고, 실행은 작업·번호·이름·고정·시각·저장된
  값을 그대로 둡니다: *Run 4's maps recomputed from its stored model; its values match.* 그리고 맵이 도착했으므로 위
  순서를 적용합니다. 아니면 아무것도 바꾸지 않습니다: *Run 4's maps were not recomputed: Modes 1 mode 1 n_eff came out
  2.44565014, stored 2.44565013. Run 4 is unchanged; Run study makes a new run from the current model.*(버전이 다르면
  *(stored by Studio 0.9.3; this is 0.9.4)*가 붙음). 서버가 이제 거부하는 문서는 *Run 4's maps cannot be recomputed:*
  와 서버의 말입니다. 가열 풀이는 단일 스레드에서 비트 단위로 재현됩니다(측정: 템플릿, 그 4모드·0.12 µm 변형, 슬래브
  예제를 각각 두 번 풀어 맵이 비트까지 같았음).
- **측정**(2026-11-25, `tools/studio_heated_retention.mjs`, 단일 스레드): 실행당 텍스트 맵은 템플릿(절점 1,726개,
  삼각형 3,334개, 모드 2개나 4개) 0.37 MB, 0.12 µm 메시 1.49 MB, 0.08 µm 2.79 MB, 가열 슬래브 예제 2.53 MB입니다.
  결과 20개에서 예산은 템플릿 실행 20개 모두(7.7 MB), 0.12 µm 10개, 슬래브 6개, 0.08 µm 5개의 맵을 최신부터
  보관합니다. 압축(단정밀도) 맵은 H1에 들어 있지 않습니다. [압축 맵](#압축-맵단정밀도)부터(2026-11-26) 탭은 0.12 µm
  20개, 슬래브 17개, 0.08 µm 15개를 보관합니다(템플릿 20개는 변환하지 않음).

검사는 `tests/simcase/studio_heated_retention.cjs`(HK2~HK4, HK6~HK9, HK12~HK14: 형식, 시드 고정 2000단계 순서열,
순서, 문구, 재계산 거부, 복구), 엔진 결과가 있을 때의 `tests/simcase/studio_heated_retention_engine.cjs`(HK1, HK5),
`tools/studio_browser/studio_multiphysics_session_browser.mjs`의 S5와 R21 단계(HK10)입니다.

### 다중물리 모델의 세션 파일(버전 15)

버전 15는 실행을 최대 20개 담는 [버전 8](#다중물리-모델의-세션-파일버전-8)입니다. 최상위 키, 실행 기록(맵 보관, 또는
`"maps": "not kept"`와 `counts`), 다이제스트, 숫자 규칙, 검사가 같습니다. 버전 8은 실행을 최대 여섯 개 담습니다.

- **언제 쓰는가.** 세션의 실행이 여섯 개보다 많을 때만 씁니다. 실행이 여섯 개 이하인 세션은 전처럼 버전 8로 바이트
  그대로 쓰므로 이전 Studio도 그대로 읽습니다. 실행이 여섯 개 이하인 버전 15 파일(손으로 고친 것)은 읽고, 다시 쓸
  때는 버전 8로 씁니다.
- **읽기.** File › Open, Open project, Restore는 실행을 최대 20개 읽습니다. 실행 21개인 파일이나 실행 일곱 개인
  버전 8 파일은 *Unsupported session format or run count.*로 거부합니다. `application`이 `"multiphysics"`가 아닌
  버전 15 파일은 버전 8처럼 거부합니다(*This session file holds a “optical” model, which this Studio does not read.*).
- **이전 Studio.** 버전 14까지 읽는 Studio(main ddb09a1)는 실행을 세기 전에 버전 15 파일을 이름을 밝혀 거부합니다:
  *This session file is version 15, newer than this Studio reads (versions 6–14). Open it in a newer Studio.*(프로젝트
  파일의 항목이면 앞에 *Heated silicon waveguide: *). 그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않습니다. 그런
  Studio와 실행을 나누려면 최대 여섯 개를 저장하십시오. 프로젝트 파일은 버전 1 그대로이며(다중물리 항목은 버전 8이나
  15), 광학 세션, 문서, 서버 응답, 결과는 바뀌지 않습니다.

검사는 `tests/simcase/studio_heated_retention.cjs`에 있습니다(HK2: main ddb09a1의 버전 8 세션
`multiphysics-v8-ddb09a1.json`을 바이트 그대로 다시 씀, HK3: 실행 2와 4~15의 고정 파일
`multiphysics-v15-thirteen-runs.json`, HK4: main ddb09a1이 읽는 것 `refusals-v15-ddb09a1.json`).

### 다중물리 모델의 세션 파일(버전 17)

버전 17은 실행이 압축 맵을 담을 수 있는 [버전 15](#다중물리-모델의-세션-파일버전-15)입니다(설계 "Session versions 16 and
17", 3절): 최상위 키, 실행 0~20개, 실행 기록과 다이제스트가 같고 `"maps"`에 `"kept"`, `"not kept"`와 함께 `"compact"`가
있습니다. 압축 맵을 가진 실행은 맵을 보관한 실행처럼 서버 응답을 담고 모든 값(n_eff, 열 범위, 결합 검사, 반복 기록)은
그대로이며, 다음 배열만 문자열로 바뀝니다(인코딩 `f32-offset-base64-v1`):

```json
"mesh": {
  "encoding": "f32-offset-base64-v1",
  "counts": {"nodes": 12606, "triangles": 24836},
  "node_coordinates": "<base64: nodes × 2 float64, little-endian, metres>",
  "field_units": {"node_coordinates": "m"},
  "triangles": "<base64: triangles × 3 uint32, little-endian>",
  "regions": "<base64: triangles × uint8>",
  "region_names": ["background", "core", "heater"]
},
"temperature": {"unit": "K", "location": "node", "values": "<base64: nodes × float32, T − range.min>"},
"coupled": {
  "temperature": {"unit": "K", "location": "element"},
  "refractive_index": {"location": "element", "n": "<base64: triangles × float32, n − n_base[region]>", "n_base": [1.444, 3.4757, 1.444], "k": null},
  "index_change": "<base64: triangles × float32>", "index_change_base": [0, 1.7e-05, 0]
}
```

- **값.** 좌표, 삼각형, 영역은 정확합니다. 노드 온도는 `range.min`에 float32 오프셋을 더한 값으로, 삼각형 맵(n, null이
  아니면 k, index_change)은 그 영역의 기준값(float64: 영역의 첫 삼각형 값, 삼각형이 없는 영역은 0)에 float32 오프셋을 더한
  값으로 읽습니다. 오프셋을 float32로 한 번 반올림한 차이는 열 범위(19 K에서 약 1 µK) 또는 영역 안 퍼짐(코어 n에서 약
  7·10⁻¹²)의 2⁻²⁴ 이하입니다. 결합 온도는 저장하지 않습니다: 삼각형마다 해독한 노드 온도 3개의 평균으로 읽으며, 버전 8이
  1e-12로 검사하는 규칙입니다. 평범한 float32 값은 굴절률 맵에 맞지 않습니다: 코어의 n은 3.48 근처에서 약 5·10⁻⁶에 걸치고,
  거기서 float32 간격은 2.4·10⁻⁷입니다.
- **크기.** 메시는 4⌈16N/3⌉ + 4⌈12M/3⌉ + 4⌈M/3⌉ 문자, 열 물리마다 4⌈4N/3⌉, 삼각형 맵마다 4⌈4M/3⌉, 대략 26.7·N + 28.0·M
  바이트(N 노드, M 삼각형)이고 키와 기준값(0.2 KB 미만)은 따로입니다. 버전 15 실행의 텍스트 맵은 약 2.7배입니다. 압축은 없습니다:
  크기가 개수로 정해지고 모든 브라우저가 같은 바이트를 씁니다.
- **언제 쓰는가.** 세션의 실행이 압축 맵을 가질 때만 씁니다(실행 수와 무관). 그 밖에는 버전 15나 8로 바이트 그대로 씁니다.
  압축 기록은 읽은 문자열 그대로 다시 쓰므로 읽고 다시 쓴 버전 17 파일은 원래 바이트와 같습니다. 압축할 수 없는 맵은 버전 17
  파일에서도 텍스트로 남습니다: 영역 이름이 256개보다 많거나, 오프셋이 float32를 넘거나(넘침, 또는 2⁻¹²⁶보다 작은 0 아닌
  오프셋), 결합 맵에 결합 원천의 노드 온도가 없을 때입니다.
- **거부**(각각 기존 머리 *Run 2's stored maps are not well formed: * 뒤), 그다음 해독한 맵에 버전 8의 모든 검사: *the maps
  are encoded as "…", which this Studio does not read.*; *a compact mesh holds counts, encoding, field_units, node_coordinates,
  region_names, regions, triangles and nothing else.*; *its counts must be whole numbers of nodes and triangles, at least 1.*;
  *triangles holds 123 bytes; its counts give 120.*; *regions is not canonical base64.*; *heat1 node temperature holds a value
  that is not a finite number.*; *refractive_index.n_base must hold 2 finite numbers, one per region.*; *a compact coupled
  temperature holds no values (it is the mean of the node temperatures).*; *regions must hold 10 integers in 0–1.*; 버전 15
  이하 파일에서는 *compact maps are read from a version 17 session file only.* 압축 맵에서 버전 8의 열 범위 검사는 해독한
  최솟값이 `range.min`, 최댓값이 `range.min`에 `range.max − range.min`의 float32를 더한 값인지 봅니다.
- **이전 Studio.** 버전 15까지 읽는 Studio(main c0dbc09)는 버전 17 파일을 이름을 밝혀 거부합니다: *This session file is
  version 17, newer than this Studio reads (versions 6–15). Open it in a newer Studio.*(프로젝트 파일의 항목이면 앞에
  *Heated silicon waveguide: *). 그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않습니다(`refusals-v17-c0dbc09.json`).
  프로젝트 파일은 버전 1 그대로이며(다중물리 항목은 버전 8, 15, 17), 복구 기록도 버전 1 그대로입니다.

검사는 `tests/simcase/studio_heated_compact_format.cjs`(HQ1 인코딩, HQ7 고정 파일 `multiphysics-v17-compact.json`의 왕복,
HQ8 버전 8·15 고정 파일의 바이트 보존, HQ9 거부, HQ10 main c0dbc09가 읽는 것, HQ11 텍스트로 남는 맵)와 엔진 결과에서
`tests/simcase/studio_heated_retention_engine.cjs`(HQ1~HQ4; `node tools/studio_heated_retention.mjs hq <dir> <out>`)에
있습니다. 2026-11-26에 잰 값(템플릿, 0.12 µm, 0.08 µm, 가열 슬래브): 노드 온도 9.53·10⁻⁷ K 이내(한계 2⁻²⁴·span + 2⁻⁵²·|T|의
0.84배 이하), 결합 온도 9.13·10⁻⁷ K 이내, n과 index_change 7.27·10⁻¹² 이내, 범위는 정확히 보존.

## 결과와 파일

고정한 기준 실행을 유지하면서 성공한 실행 최대 여섯 개를 보관합니다. 모드의 장 분포를 보거나 두 실행을
비교할 수 있습니다. 모드 번호는 유효 굴절률 순위이며, Compare가 두 실행 사이의 모드를 장 겹침으로 짝짓습니다. 장 색상은 모드마다
벡터 크기를 따로 정규화한 값이며, 광학 전력이나 공통 물리 색상 척도가 아닙니다.

### 모드 표

결과에는 실행마다 표 하나, | Mode | n_eff | Polarization | Loss (dB/cm) | A_eff (µm²) | n_g |가 광 애플리케이션에 나오고,
다중물리 모델의 Modes 1 페이지에는 n_g가 없는 같은 표가 나옵니다. “Modes are ranked by effective index.”(광 애플리케이션은 “Compare matches them between runs by field overlap.”을 덧붙임) 모든 값은 저장된 중심 장
`unnormalized_electric_field`에서 정의되므로 Studio, 엔진, 이전 세션 파일이 같은 샘플에서 같은 값을 얻습니다.

- **Polarization**은 창의 모든 삼각형에 대한 TE 비율 `f_TE = Σ A_T |E_x|² / Σ A_T (|E_x|² + |E_y|²)`입니다(열
  도움말: “TE = share of |E_x|² in |E_x|² + |E_y|², x horizontal”). 낱말과 TE 백분율로 보여 줍니다(예:
  *TE-like · 98.2 % TE*). TM-like 칸은 TM 비율을 먼저 씁니다: *TM-like · 96.9 % TM (3.1 % TE)*. hybrid 칸은 둘 다
  씁니다: *hybrid · 21.7 % TE / 78.3 % TM*. 두 비율은 한 값에서 나옵니다: TE는 f_TE × 100을 소수 한 자리로
  반올림한 값, TM은 100에서 그 반올림한 TE를 뺀 값이므로 보이는 두 값의 합은 정확히 100.0입니다. Studio의 낱말은 f_TE ≥ 0.9이면 **TE-like**, f_TE ≤ 0.1이면 **TM-like**, 그 밖에는
  **hybrid**이며, 엔진은 수만 저장합니다(`te_polarization_fraction`, [결과 형식](overview.md)).
- **축퇴 쌍**: 한 실행에서 Re n_eff 차이가 1e-3 이하인 이웃한 두 모드는(둘 다 비율이 있을 때) 합친 칸 하나 *pair (n_eff within 1e-3) ·
  50 % TE together*(두 비율의 평균)를 씁니다. 도움말은 각 모드의 편광이 정의되지 않는다고 밝힙니다(쌍 안의
  어떤 회전도 해입니다). 장 보기의 모드 선택은 그 모드를 *pair*로 부릅니다. 임계값이 1e-3인 까닭은 메시가 대칭 쌍(정사각형
  코어)을 40~10 nm에서 1e-4~6e-4만큼 갈라 놓는데, 이는 같은 메시에서 솔버의 n_eff 오차보다 작기 때문입니다. 아주 성긴
  메시에서 생길 수 있는 1e-3 초과의 분리는 표시되지 않으며, 그때 각 모드의 편광은 메시가 고른 회전입니다.
- **창 가장자리의 모드(round 17).** 닫힌 창에서 창 가장자리에 닿는 형상은 그곳에서 PEC 벽을 만나므로, 대부분 그
  형상 안에 있는 모드(기판 슬랩 모드)의 n_eff는 코어뿐 아니라 창에도 달려 있습니다. Studio는 실행에 저장된 표본과 형상으로(엔진과
  파일은 그대로) 창 가장자리에 닿는 형상마다, 무게중심이 그 형상 안에 있는 삼각형(형상이 겹치면 기하 계약처럼 나중 형상이
  이김)에서 모드 |E|²(Σ A_T |E_T|², 세 성분 모두)의 몫 *f*와, 무게중심이 그 형상이 닿는 창 가장자리에서 300 nm 안에 있는
  삼각형의 몫 *g*를 구합니다. *f*가 가장 큰 형상에서 *f* > 0.5이고 *g* ≥ 0.01이면 그 모드 행 아래에 안내 행이 *Mode 1 is
  mostly in Substrate (99 % of |E|²), which touches the window edge; its n_eff depends on the closed window. Use
  Open boundary to leave that edge open.*로 나오고, Compare도 그 실행에 대해 같은 말을
  되풀이합니다(*A · Run 3: Mode 1 is …*). 그런 실행이 열린 실행의 어떤 모드와도 짝지어지지 않는 까닭도 이것입니다. round 22(V3)부터 Compare가 짝지은 모드가
  없고 한 실행의 모드 1에 그 안내가 있으면, 빈 짝 줄(*No mode of A matches a mode of B; the plots show mode 1 of each run, not
  matched.*)에 그 실행에 대해 *A · Run 6: its modes are mostly in Substrate, which touches the window edge; the core mode was not
  found.*와 링크 **Open Run 6 in Results**가 붙습니다. 링크는 입력을 바꾸지 않고 그 실행을 Results에 보여 줍니다. 짝지은 모드가
  있으면 이 줄은 없습니다. round 18부터 Results에서
  마지막 그런 안내 아래 행에 **Use Open boundary**와 **Set Modes to find to 4**(실행의 Modes to find + 2, 많아야 8; C0 전에는 *Find 4 modes*)가
  있습니다: 각각 평소의 메시지와 함께 그 입력을 정하고 아무것도 실행하지 않으며, 현재 입력이 이미 그렇다면 나오지 않습니다.
  C0부터 모드를 더 찾으면 코어 모드에 닿는다고 말하는 문구는 없습니다: 기판 위 닫힌 창에는 코어 모드보다 위에 기판 모드가
  많습니다(기판 위 스트립의 코어 TE 모드는 기본 닫힌 실행의 32번째 모드입니다). *g*의
  0.01 경계는 측정 뒤에 고른 경험적 기준입니다(엔진 장, Linux): 기판 위 스트립(Core 500 × 220 + Substrate 3000 × 700 nm)에서
  두 모드 모두 *f* 0.994, *g* 0.72입니다. 창 전체에 걸친 슬랩 위에 그린 리브에서 리브 모드는 *f* 0.60~0.71이지만 *g*가
  1.4e-4~2.5e-3이라 밝히지 않고, 슬랩 같은 모드는 *g*가 0.087 이상입니다. 20 nm만 식각한 리브(*g* 0.024와 0.046, 창을 넓히면
  n_eff가 약 1e-3 움직임)는 밝힙니다. 창 가장자리에 형상이 없는 템플릿에서는 나오지 않습니다. 열린 실행과 장이 없는 실행은
  검사하지 않습니다.
- **Loss (dB/cm)**는 Im n_eff에서 구합니다: dB/cm = 20 · log10(e) · k0 · Im(n_eff) / 100, k0 = 2π / λ0(1/m 단위,
  exp(−iωt), Im n_eff > 0이 손실). 이는 엔진의 `propagation_loss = (40π / ln 10) · Im n_eff / λ0`(dB/m)를
  100으로 나눈 값이며 유효숫자 4자리까지 보입니다(*37.49 dB/cm*). 닫힌 창에서 이 열은 재료 흡수(k)만 세며,
  열 머리글 둘째 줄(*absorption only (closed window)*), 모든 칸의 도움말, 표 아래 안내가 그렇게 밝힙니다: 도움말은 “Absorption (material k) only; leakage
  and radiation are not computed in a closed window”, 안내는 “Absorption loss counts material absorption (k)
  only. Leakage and radiation are not computed in a closed window.”입니다. 모든 Im n_eff가 정확히 0이면 행마다
  *0 dB/cm*(계산된 누설 0이 아니라 무손실 실행)를 쓰고, 안내는 “Absorption loss counts material absorption (k)
  only: all materials have k = 0 at this wavelength, so it is 0 dB/cm. Leakage and radiation are not computed
  in a closed window.”입니다. 광 애플리케이션은 닫힌 실행의 안내에 “For leakage, choose Open boundary in
  Physics › Optical modes.”를 덧붙입니다. [열린 경계](#광학-작업-공간의-열린-경계)가 있는 실행은 자기 칸을
  씁니다. 열린 경계(PML)가 있는 다중물리 결과는 Im n_eff가 PML로의 누설을 포함하므로 머리글
  둘째 줄이 *absorption + leakage into the PML*이고, 도움말은 “Material absorption (k) and leakage into the PML of the open boundary”, 안내는
  “Loss includes material absorption (k) and leakage into the PML of the open boundary. Leakage depends
  on what lies outside the window: shapes touching an open edge continue through the PML.”입니다. round 24(B6)부터
  모든 표가 결과, Compare, 가열 모델에서 열 이름을 **Loss (dB/cm)**로 씁니다(전에는 닫힌 창의 열이 **Absorption loss
  (dB/cm)**). Compare는 같은 값을 같은 둘째 줄이 붙은 *Loss (dB/cm)* 아래 *Loss A (dB/cm)*, *Loss B (dB/cm)*로 보이며, 한쪽은
  닫힌 창이고 다른 쪽은 열린 경계이면 묶음에 둘째 줄이 없고 표 아래 안내가 각 쪽이 무엇을 세는지 밝힙니다. 문턱값은 없습니다:
  0이 아닌 Im n_eff는 아무리 작아도 그대로 보입니다. 엔진은 k > 0인 재료나 PML이 있을 때만 복소 n_eff를
  돌려주며, 무손실 문제는 실수 n_eff를 주므로 그 Im은 정확히 0입니다. 광 애플리케이션의 재료와 가열 템플릿은
  무손실이라 0 dB/cm로 읽히고, 다중물리 세션이나 모델 파일은 복소 n_eff(손실 재료나 PML)를 가질 수 있으며 그
  손실은 숫자로 보입니다. 손실은 표시만 바꾸며 결과와 세션 형식은 그대로입니다.
- **A_eff (µm²)**는 창의 모든 삼각형에 대해 세 성분을 모두 쓴 유효 면적 `(Σ A_T |E|²)² / Σ A_T |E|⁴`,
  `|E|² = |E_x|² + |E_y|² + |E_z|²`를 유효숫자 4자리로 보인 값입니다(열 도움말: “Effective area
  (∫|E|²)²/∫|E|⁴ over the window, all three field components”, `effective_area`, [결과 형식](overview.md)).
  흔한 모드 솔버 형식이며 벡터 비선형 면적이 아닙니다. 축퇴 쌍의 각 모드는 자기 값을 보이고, 도움말은 그 값이
  쌍 안의 회전에 따라 달라진다고 밝힙니다. 스칼라 다중물리 결과는 엔진의 |φ|² 면적을 보입니다.
- **n_g**(광 애플리케이션만)는 **Also compute group index**를 켠 실행의 엔진 군굴절률이며 소수 4자리로
  보입니다. 열 도움말은 “n_g = n_eff − λ0 dn_eff/dλ0: central difference over λ0 ± 1 nm (3 solves),
  materials evaluated at each wavelength”입니다. 칸은 두 경우에 **—**입니다.
  - 실행이 n_g를 계산하지 않았을 때. 도움말은 “Turn on Also compute group index in Study or Optical modes”이고, 모드
    표 위 줄에 *n_g: Off · turn on in Study or Optical modes*가 나오고 머리글은 *n_g*뿐입니다(Compare도 두 실행 모두
    n_g가 없을 때 n_g 열이 좁게 유지되도록 표 위 줄에 같은 말을 보여 줍니다).
  - 엔진이 옆 파장에서 그 모드를 대응시키지 못했을 때(`null`, 예: 축퇴 쌍의 한 모드). 그 실행을
    한 탭에서는 도움말이 엔진의 이유 *Not matched: vacuum_wavelength 1.549 um: …*를 보입니다. 세션
    파일은 이유를 보관하지 않으므로, 파일을 연 뒤에는 “Not matched at λ0 ± 1 nm; the reason is not
    kept in session files”입니다.
- 장 보기의 모드 선택은 *Mode 1 · TE-like · n_eff 2.44406001*처럼 읽힙니다.

Run details는 비율과 유효 면적의 출처를 밝힙니다. 이 탭에서 계산한 실행은 *computed by the engine from the saved
field*, 세션 파일에서 연 실행은 *computed by Studio from the saved field*입니다(광 버전 6과 7은 비율이 아니라
샘플을 저장하며, 파일은 이전과 똑같이 써집니다). 다중물리 실행은 엔진 값을 씁니다. Studio가 그 값을 보관하기
전에 저장한 버전 8 실행이나 스칼라 정식화 실행은 “—”를 보여 줍니다(도움말: *Run again to compute*, 또는 스칼라
정식화에는 편광이 없음). 유효 면적도 같은 규칙을 따릅니다. 버전 6과 7 파일의 광 실행은 Studio가 저장 샘플에서
계산한 값을 보이고(Run details: *Effective area · computed by Studio from the saved field*), Studio가 그 값을
보관하기 전에 저장한 버전 8 실행은 *Run again to compute*와 함께 “—”를 보입니다. 세션 버전은 바뀌지 않으며 광
버전 7 파일은 이전과 바이트 단위로 같게 써집니다. 버전 8 파일은 이제 복소 유효 굴절률 `{re, im}`도 읽습니다. 실행 표 CSV의 `candidate`
열 이름은 그대로입니다. [버전 9](#광학-세션-파일버전-9) 광학 세션은 실행마다 엔진의
`te_polarization_fraction`과 `effective_area`를 보존하므로, 그 파일에서 연 실행은 *computed by the engine from
the saved field*를 보이고, 그 파일이 장을 보존하지 않은 실행은 *saved in the session file; its fields were not
kept*를 보입니다.

입력 JSON은 설계를, 세션 JSON은 검증된 결과까지 저장합니다. 열기로 복원하며
입력 파일은 64 KiB, 세션은 16 MiB로 제한합니다. CSV·PNG 내보내기도 제공합니다.
작업공간 형식은 headless simcase JSON 문서와 다릅니다. 새로고침 후에는
Restore last session from this browser로 완료된 브라우저 스냅샷을, Open session으로 파일을 명시적으로
복원합니다. 저장 대기 중인 변경은 백업이 아닙니다.

입력 파일은 버전 7이며, study 설정을 담으면 [버전 8](#입력-파일의-study-설정버전-8)입니다. 버전 7은 버전 6(단위·이름 일괄 변경)에 Joule 가열 입력(`model.joule`, 길이 mm,
`units.joule_length`)을 더했습니다. 버전 6 파일도 기본 Joule 입력으로 계속 읽으며, 인터페이스가
전류와 열뿐인 프로젝트는 Joule 가열 애플리케이션으로 열립니다. 코어 높이·파장·코어 메시 크기·형상 목록은
nm, 열 판은 mm로 각각 단위와 함께 기록하고, 열 판의 열유속 변은 안쪽 방향 열유속으로 기록합니다
(버전 5는 바깥 방향 열유속을 저장했습니다). 버전 1–5 입력 파일은 다른 뜻으로 읽지 않도록 버전을
밝혀 메시지와 함께 거부하므로 입력을 다시 넣고 새 파일로 저장하세요. 브라우저 초안과 입력 복구는
새 저장 키(`openphysics.studio.workspace.v2`, `openphysics.studio.recovery.v2`)를 쓰므로 이전
Studio가 저장한 초안은 나타나지 않습니다. 결과마다 실행 당시 입력을 보존하고 장 윤곽선·비교·
CSV/PNG 내보내기에도 반영합니다.

실행 표 CSV(`studio-runs.csv`)는 모든 양의 열을 `name [unit]` 머리글과 SI 값으로 씁니다.
`core_width [m]`·`core_height [m]`(사각형 하나인 설계), `vacuum_wavelength [m]`,
`core_element_size [m]`, `effective_index [1]`이며, 작업·이름·고정·완료 시각·`core_material`·
모든 형상을 설명하는 `shapes` 열(페이지처럼 nm)·후보 번호에는 단위가 없습니다. `effective_index [1]`은
Re n_eff입니다. 이전 열이 모두 제자리에 있도록 `origin` 뒤에 두 열이 붙습니다: `effective_index_imag [1]`은
exp(−iωt) 아래의 Im n_eff(n_eff가 실수인 무손실 실행은 0), `group_index [1]`은 군굴절률을 계산한 실행의
n_g(실행에 없거나 그 모드에 값이 없으면 빈칸)입니다.

광학 세션 파일은 버전 7이며 입력은 버전 7 입력 파일입니다(버전 6 세션도 계속 읽고, 그 입력은 버전 6 입력
파일로 읽습니다. 다중물리 모델은 [버전 8](#다중물리-모델의-세션-파일버전-8)로, 버전 7이 담을 수 없는 실행이 있는
세션은 [버전 9](#광학-세션-파일버전-9)로 저장합니다). 버전 6은 단위·이름 일괄 변경 이후의 형식입니다. 작업공간은 형식 0.3 문서(`"1550 nm"` 같은
양 문자열의 길이, 정확한 `physmat:` 이름의 재료)를 만들고, 실행 기록마다 결과의
`effective_index`(exp(−iωt)의 Re와 Im)와 미터 단위 `node_coordinates`를 가진 장 표본을 보존합니다.
버전 1–5 세션은 이전 이름과 문서 길이 단위의 결과를 담고 있어, 다른 뜻으로 읽지 않도록 버전을
밝혀 메시지와 함께 거부합니다. 버전 6 세션의 입력은 버전 6 입력 파일과 같습니다. 설계를 다시 넣어
실행하고 새 세션을 저장하세요.

실행 전에 `/api/workspace/capabilities/v8`을 확인합니다. 계약 버전 8(모드 1–8개 실행을 위해 버전 7에서
고정 `mode_count: 2`를 settings에서 빼고 `mode_count_range: [1, 8]`, `mode_count_default: 2`를 그 옆에 둠.
버전 7은 버전 6과 내용이 같으며 버전 7 입력·세션 파일을 저장하는 작업공간용. 버전 6은 버전 5와 내용이 같으며
버전 6 파일과 문서 검사의 코드 있는 `diagnostics`용)과
`optical-shapes-v8` 어댑터(요청한 모드 수를 넣은 `optical-shapes-v7` 문서)는 nm 단위 계산창, 최대 형상 여덟 개·다각형 꼭짓점 열두 개,
형상 종류와 `physmat:` 이름을 가진 재료 열 가지, 파장 1400–1700 nm와 코어 메시 20–60 nm
범위(양 문자열), 고정된 계산창·경계 조건, 모드 수 범위, `optical: true`, `coupled: false`,
`simcase_version`을 알립니다. 작업공간 요청(`workspace_instance`를 밝힌 요청)이 `/api/validate`나
`/api/run`에 보낸 `em.modes2d` 물리의 `mode_count`가 범위 밖이면 *Modes to find must be a whole number
from 1 to 8 (got 9).*로 거부합니다. 0, 9, 2.5, 2.0, `"2"`, `true`는 거부되며, 단일 페이지 Studio의 요청은
문서 자체의 규칙으로 읽습니다. 계약이 없거나 다르면 실행을 차단하며
**Check connection**으로 재시도합니다. 실행 시 보고된 simcase 패키지 버전을
실행 당시 형상·파장·코어 메시와 함께 기록하고 세션 JSON에도 보존합니다. 이전 capability
엔드포인트(`/api/workspace/capabilities`와 `/v2`–`/v7`)는 같은 경로와 schema 버전으로 유지하며, `/v7`은 고정된 모드 두 개를 그대로 알립니다. 모든 어댑터가 이제 형식 0.3 문서를 쓰고
새 결과 이름을 읽으므로 각각 계열의 다음 어댑터 버전(`optical-fixed-v2`, `optical-rectangle-v4`와
`-v5`, `optical-shapes-v6`와 `-v7`)을 알리고 값은 양 문자열입니다. 전체 엔진 의존성이나 Git
이력을 나타내는 정보는 아닙니다.

### 입력 파일의 study 설정(버전 8)

버전 8은 버전 7의 `model`에 광학 study 설정을 `model.joule` 뒤에 더한 것입니다. `modeCount`(Modes to find,
1–8의 정수)는 2가 아닐 때만, `groupIndex`(`true`)는 **Also compute group index**를 켰을 때만 씁니다.
모드 2개에 상자가 꺼진 입력은 이전과 바이트 단위로 같은 버전 7로 쓰므로 이전 Studio에서도 열리며, 버전 6·7
파일을 열어도 다시 쓰지 않습니다. 버전 8 파일은 두 키를 검사해 읽습니다(1–8 밖의 `modeCount`나 boolean이
아닌 `groupIndex`는 거부). 값이 기본값이면 버전 7 입력으로 읽습니다. 입력 파일을 버전 7까지 읽는 Studio는
버전 8 파일을 *Unsupported project format or version.*으로 거부합니다. 실행은 입력을 버전 7로 보존하며, 실행의
study는 `settings.mode_count`와 군굴절률이 담습니다. 실행이 없는 세션은 입력만으로 설정을 정합니다(버전 7
입력이면 2와 꺼짐).

### 입력 파일의 닫힌 창 검색(버전 10)

버전 10은 버전 8에 `model.searchTarget`을 더한 것입니다. 닫힌 창에서 **Modes to return**의 *Nearest to n_eff*에 넣은
굴절률이며, 1.45보다 크고 설계의 가장 큰 굴절률보다 작은, 소수 셋째 자리까지의 수입니다. Nearest to n_eff를 골랐을 때만
씁니다. *Highest n_eff above 1.45*이면 버전 7이나 8, 열린 경계이면 버전 9를 전과 바이트까지 같게 쓰고, 그 버전들은 전처럼
읽습니다. 버전 9에는 열린 경계의 목표가 들어 있으므로 닫힌 창의 목표는 담지 않습니다. `model.openBoundary`가 있는 버전 10
파일은 거부하고, 굴절률이 없거나 그런 수가 아닌 파일도 거부합니다. 버전 10 전의 Studio는 이 파일을 *Unsupported model file
format or version.*으로 거부합니다. 그런 입력을 담은 세션은 버전 11로, 실행이 더 높은 버전을 필요로 하면 그 버전으로 씁니다.

### 열린 경계 문서(optical-shapes-v9)

`/api/workspace/capabilities/v9`는 버전 8에 어댑터 `optical-shapes-v9`와 `open_boundary` 블록을
더한 것입니다. 페이지는 버전 8을 확인하며, 슬라이스 P2부터 이 선택을 제공합니다
([광학 작업 공간의 열린 경계](#광학-작업-공간의-열린-경계)). 어댑터의 문서 작성기
(`openBoundary: {edges, thickness, target}`를 받은 `opticalDocument`)는 계산창의 어느 변이든 열 수 있습니다.

- 열린 변마다 두께 *t* = 1 µm(1000 nm, 제공하는 유일한 값)의 완전 정합층(PML)이 3 × 2.4 µm
  계산창 **바깥**에 놓입니다. 그 변에서 영역이 *t*만큼 커지고 바깥 벽은 PEC입니다. 닫힌 변은 PEC 벽입니다.
- 열린 변에 놓인 다각형 변은 층을 지나 곧게 이어지고, 형상의 모서리에서 열린 두 변이 만나면 모서리
  정사각형도 채웁니다(계산창 바닥을 채운 기판은 바깥 벽까지 닿음). 원은 변과 한 점에서만 만나므로
  이전처럼 씁니다.
- PML 설정은 고정입니다: `pml_strength` 3, `pml_order` 2, `pml_minimum_physical_fraction` 0.5,
  `pml_search_mode_count` 32.
- **Search near n_eff**(`target_effective_index`)는 1.45보다 크고 설계의 최대 굴절률보다 작습니다.
  기본값은 재료의 1550 nm 굴절률로 구한 (n_max + n_SiO2) / 2를 소수 둘째 자리로 반올림한 값입니다
  (실리콘 코어는 2.46).
- slice T2부터 고정 설정 뒤에 t_low = (t + n_SiO2) / 2(소수 둘째 자리) 근처 후보 16개의 두 번째 검색을
  더합니다. t = 2.46이면 `"pml_additional_searches": [{"target_effective_index": 1.95,
  "pml_search_mode_count": 16}]`입니다([추가 검색](pml_modes.md#추가-검색)). t_low는 천분의 일 단위로
  계산하고 반은 올립니다(2.20 → 1.82, 사파이어 1.60 → 1.52, 질화규소 1.72 → 1.58). t가 1.466 미만이면 두
  번째 검색이 없습니다. t_low가 하한 1.45로 반올림되기 때문이며(1.465 → 1.45), 이런 실행은 t 근처만
  검색합니다.
- 열린 경계에서는 군굴절률을 계산하지 않습니다.

모든 변이 닫혔거나 `openBoundary`가 없으면 문서는 `optical-shapes-v8` 문서와 바이트 단위로 같고 결과도
그 문서의 결과입니다. 작업공간 요청의 `em.modes2d` 물리에 다른 `pml`(다른 두께, 서로 다른 두께, 다른 고정값)이 있거나, 목표가 1.45 이하이거나, 영역이 열린 변에서만 그 두께만큼 커진 계산창(nm)이 아니면 *The open boundary of a workspace run has a PML of 1 µm on each open edge with strength 3,
order 2, physical fraction 0.5, a search of 32 candidates near the target and one of 16 near (target +
1.444) / 2 to two decimals; a PML check has strength 6 and one search of 16.*로 거부합니다. 실행(강도
3)은 t = 1.466부터 그 목표의 두 번째 검색을 정확히 하나(정확한 십진수 목표, 정수 개수 16) 가져야 하고,
1.466 미만과 PML 점검에서는 가지지 않습니다. t = 1.466 이상인데 두 번째 검색이 없는 실행은 Studio가 slice
T2로 갱신되기 전에 열린 페이지의 문서이며 *This page was loaded before Studio was updated; reload the
page to run again.*으로 거부합니다. 페이지에는 저장된 문서를 보내는 경로가 없습니다: 실행, PML 점검,
사전 점검, 메시 미리보기, 실행의 입력으로 다시 한 실행 모두 입력에서 문서를 만들고, 세션·프로젝트·대기
작업 파일은 문서를 보존하지 않습니다. `/api/workspace/capabilities/v9`는 `additional_search_count` 16과
`additional_search_target` "(target + n_SiO2) / 2, two decimals"를 나열합니다. PML 결과는
[PML 모드 규칙](pml_modes.md)을 따르는 후보입니다.

검증에서 드러난 열린 경계의 한계:

- **검색 목표는 둘.** 후보는 **Search near n_eff**에 가장 가까운 고유값과, slice T2부터 t_low = (t +
  n_SiO2) / 2에 가장 가까운 고유값이며 각 목표 주변은 PML 자체의 모드로 붐빕니다. 2.46 근처 검색만으로는
  실리콘 기판 위 스트립의 클래딩 굴절률 근처 세 번째 모드(n ≈ 1.486 + 0.008i, 약 2800 dB/cm)를 놓치지만
  1.95 근처 검색이 찾습니다(W1). 두 검색에서는 Re n_eff가 가장 큰 적격 후보가 모드이며 닫힌 실행처럼 Re
  내림차순으로 나열합니다. 두 검색이 모두 찾은 후보는 한 번만 남깁니다. 두 목표 모두에서 먼 모드는 여전히
  놓칠 수 있으니 Search near n_eff를 옮겨 찾습니다. t가 1.466 미만이면 검색은 하나입니다(위 참조). 순위는
  PML이 지배하는 후보를 빼는 데 최소 물리 비율 0.5에 기대며, 원하는 낮은 Re 모드 위에 있는 모드 수보다
  적게 요청하면 그 모드는 돌아오지 않습니다([추가 검색](pml_modes.md#추가-검색)).
- 열린 경계의 엔진 검증(P1의 V1–V8, P3의 모드 식별과 군굴절률)은 P1의 단일 검색 문서를 풉니다
  (`tests/simcase/open_boundary_fixtures.py`의 `build(..., single=True)`). 이 검증은 선택 규칙이 아니라
  PML과 후처리를 검증합니다. 두 검색을 쓰는 Studio 기본값은 W1, W4, W6과 Studio 점검이 다룹니다.
- **1 µm와 32인 이유.** 메시를 고정하면 1.5나 2 µm 층은 손실을 최대 0.02 %, n_eff를 약 1e-8만
  바꾸므로 정확도를 높이지 않습니다. 대신 목표 근처에 PML 모드를 늘려 기판 위 스트립의 TM 유사 모드를
  후보 16개 밖으로 밀어냈습니다. 32이면 시험한 모든 두께에서 그 모드를 찾습니다.
- **기본 메시의 오차.** 기본 메시는 기판 위 스트립의 손실을 약 3 % 크게 냅니다(요소 길이 0.7, 0.5,
  0.35배에서 외삽한 28.35, 988.7 dB/cm에 대해 TE 유사 +2.8 %, TM 유사 +1.8 %). 해석적 극에 대한 누설
  슬래브도 같은 크기의 독립적 검사입니다(기본 메시에서 TE +2.96 %, TM −1.41 %). 처음 등록한 수렴
  검사(× 1, 0.7, 0.5)는 실패했습니다(TE 유사 손실 변화 0.096, 0.301 dB/cm). 그래서 그 결과 뒤에 0.7, 0.5,
  0.35배로 다시 등록했습니다. 계획의 근거였던 값(0.7, 0.5배에서 28.72, 28.55 dB/cm)은 정제 거리를 고정해도,
  함께 줄여도 재현되지 않았습니다.
- **PML 설정도 검색의 일부입니다.** PML 두께·세기·차수를 바꾸면 PML 자체 모드의 스펙트럼이 바뀌어
  고정된 검색이 모드를 놓칠 수 있습니다. 2.46 근처 후보 32개 검색에서 기판 위 스트립의 TM 유사 모드는
  세기 1.5에서 빠집니다. 페이지는 이 설정을 바꾸지 못하게 합니다.
- 처음 등록한 두께 검사(V4: 두께마다 창을 다시 메시, 후보 16개)는 네 번 실패했습니다. 1.5 µm에서
  TE 유사 손실이 +1.28 %, n_eff가 8.7e-4 바뀌었고(다시 메시한 차이: 요소 길이 0.7배에서 −0.31 %,
  4.3e-4), TM 유사 모드는 2 µm와 세기 1.5, 6에서 빠졌습니다. 한 메시와 후보 32개로 다시 등록한 검사는
  다섯 번째로 실패했습니다(세기 1.5에서 TM 유사 모드 누락). 이제 PML 독립성은 모든 기준 모드에 닿는
  검색으로, 제공하는 검색의 완전성은 따로 검사합니다.
- 필터 검사(V8)는 처음에 해석적 슬래브 모드가 극에서 1e-3 이내로 돌아오기를 요구했는데, 이 허용치는
  등록한 값이 아니라 테스트를 쓸 때 정한 값입니다. 모드 1–4개에서 실패했습니다. 기본 메시에서 돌아온 TE
  모드는 극에서 4.76e-3 떨어져 있으며, 이는 슬래브 수렴 검사가 재는 이산화 오차입니다(그 검사는 요소 길이
  1/4배에서만 n_eff를 1e-3 이내로 요구). 그 결과 뒤에 극에 가장 가까운 모드를 해석적 모드로 보고, 슬래브
  검사의 기본 메시 기준(손실 3.5 % 이내, 측정값 +2.96 %)을 만족하도록 했습니다. 처음의 놓친 모드 규칙도
  슬래브에서 실패했습니다. 1.95 근처 검색이 찾는 슬래브의 가로 고차 모드(Re 2.38–1.90, 5번째 이후)까지,
  즉 요청한 수 밖의 모드를 셌기 때문입니다. 그 결과 뒤에 놓친 모드는 두 검색의 물리 모드 중 요청한 수 안에
  들면서 돌아오지 않은 모드로 정했습니다. 그런 모드는 모드 8개를 요청한 기판 위 스트립의 1.486 근처 모드
  하나뿐입니다.

### 닫힌 창 탐색 문서(optical-shapes-v10)

`/api/workspace/capabilities/v10`은 버전 9에 adapter `optical-shapes-v10`과 `closed_target` 블록(`default`
*(n_max + n_SiO2) / 2 at 1550 nm, two decimals*, `bounds` *above 1.45 and below n_max*)을 더한 것입니다. adapter의 빌더
(`opticalDocument`에 `searchTarget`)는 닫힌 창에 **Search near n_eff**를 더합니다: 모든 가장자리가 닫혀 있으면
`physics.em1`의 다른 키 뒤에 `"target_effective_index": t`가 붙고, 엔진은 *t*에 가장 가까운 고윳값 `mode_count`개를
(Re > 0, 1.45 문턱 없이) Re n_eff가 큰 순서로 돌려줍니다. 엔진은 바뀌지 않습니다: `simcase.modes_document`가 이미 그 키를
커널의 목표로 옮깁니다. `searchTarget`이 없으면 문서는 `optical-shapes-v8`(열린 가장자리가 있으면 `-v9`) 문서와 바이트까지
같습니다. `tests/simcase/studio_closed_target.cjs`가 닫힌 문서 24개(템플릿과 기판 위 스트립, 모드 1·2·8개, 군굴절률
있음/없음, 모든 가장자리를 닫은 경우)를 main 13f07f4가 쓴 것과 비교합니다. 열린 가장자리가 있으면 열린 경계가 자기 목표를
쓰고 `searchTarget`은 읽지 않습니다.

닫힌 목표가 있는 작업 공간 요청은 쿼리에 capabilities v10을 적습니다(`workspace_instance` 옆에
`workspace_capabilities=10`). 다른 닫힌 목표는 각각 이유와 함께 거절됩니다: 숫자가 아닌 목표(*Search near n_eff must be
a number (got "2.46").*), 1.45 이하이거나 설계의 1550 nm 최대 굴절률 이상인 목표(정확한 십진수로 비교; *Search near n_eff in
a closed window must lie above 1.45 and below 3.4777 (the design's largest index) (got 1.45).*), `pml_additional_searches`가
있는 목표(*A closed-window search has one target; pml_additional_searches belongs to an open boundary.*), capabilities v10이
없는 요청의 목표(*Search near n_eff in a closed window needs workspace capabilities v10; reload the page.*). 목표가 없는 같은
문서는 전처럼 받습니다.

검증(`tests/simcase/test_studio_closed_target.py`, 사전 등록; 기준값은 main 13f07f4, Linux에서 측정):

| 검사 | 경우 | 결과 |
|---|---|---|
| K2 | 기판 위 스트립(Core 500 × 220 nm, Substrate 3000 × 700 nm), 닫힌 창 @2.46 | 모드 1개: 2.43931663(코어 가둠 0.912, TE 0.981); 모드 2개: 2.48623178(기판)과 2.43931663. 기본 닫힌 실행의 두 모드는 기판 모드(3.42534929, 3.39599656)이고 코어 TE 모드는 그 실행의 32번째 모드. CI 결과 뒤 다시 등록(2026-11-24, 사전 아님): 목표 모드는 같은 메시에서 목표 없는 모드 40개 닫힌 실행의 해당 모드와 1e-8 안에서 같고, 2.43931663과 2.48623178은 2e-4 안의 기준값입니다. 메시가 CPU마다 다를 수 있기 때문입니다(아래). 처음 등록한 대로(절대값 ±1e-8)는 AVX2 디스패치에서 −1.93e-5로 실패했습니다 |
| K3 | 닫힌 창 @2.46과 열린 기본값(Compare의 짝짓기) | 코어 모드끼리 짝, 겹침 0.988, Δn_eff −1.95e-3 |
| K4 | 창 전체 폭의 220 nm Si 막, @2.85, 요소 길이 × 1, 2/3, 1/2, 1/3, ±1.2 µm PEC 사이 1D TE 전달 행렬 2.84948947과 비교 | 오차 −4.80e-3, −2.46e-3, −1.99e-3, −1.02e-3(음수, 줄어듦; × 1에서 \|오차\| ≤ 5e-3) |
| K5 | 기판 위 막, 2.84916936과 비교 | 막 같은 모드(가둠 0.94)는 모드 2개 중 2번째; 오차가 각 수준에서 K4의 오차와 4.4e-4 안(기준 5e-4) |
| K6 | 템플릿 @2.46, 모드 2개 | 기본 닫힌 실행의 n_eff와 5e-15 안 |
| K7 | 기판 위 스트립 @2.46, 모드 4개, 폭 3, 4, 5, 6 µm 창, 500·1000 nm 두꺼운 기판, BOX 800·300 nm | 8개 중 8개에서 코어 모드가 3, 3, 3, 4, 4, 3, 3, 4번째로 나옴 |
| K8 | n_g, 닫힌 창 @2.46, 모드 1개 | 4.19234, 열린 실행의 Re n_g 4.19152와 비교(기준 2e-3) |
| K13 | 템플릿 @2.46, 모드 4개 | 4번째 모드는 클래딩보다 낮은 1.39191472(2e-4 안의 기준값; 같은 메시의 목표 없는 값과 1e-8 안에서 같음. AVX2 디스패치에서 +3e-8이 나와 K2와 함께 다시 등록): Studio는 이를 목록에서 뺍니다([닫힌 창의 탐색](#닫힌-창의-search-near-n_eff)) |

닫힌 탐색의 한계:

- **고정된 목표는 코어 모드의 n_eff가 목표에 가장 가까운 기판 모드들 사이에 있을 때만 코어 모드에 닿습니다.** 실리콘 기판
  위 닫힌 창에는 코어 모드 주위에 기판 모드(PEC 벽 사이 슬랩의 가로 고조파)가 많습니다. 2.46 근처 모드 4개로 500 × 220 nm
  스트립의 코어 모드는 나오지만, 다른 코어에서는(등록 뒤 측정, 기준 아님) 8개 중 3개에서만 나왔습니다: 폭 400, 450, 600,
  700 nm와 높이 250 nm에서는 나오지 않았습니다(550 nm 코어 모드 2.511은 닫힌 실행의 31번째, 450 nm의 2.348은 34번째). 작은
  변화(폭 480·520 nm, 높이 230 nm, 1500·1600 nm, 코어 메시 25·40 nm)에서는 8개 중 7개에서 나왔고, 높이 210 nm에서는 기판 모드와
  섞여(가둠 0.37과 0.46) 어느 쪽도 코어 모드가 아닙니다. 다른 코어에서는 Search near n_eff를 코어 n_eff의 어림값으로 정하십시오.
- **닫힌 값과 열린 값은 다릅니다.** 닫힌 창의 PEC 벽은 n_eff를 옮기고(기판 위 스트립에서 열린 기본값 대비 −1.95e-3), 기본
  메시의 이산화 오차도 같은 크기입니다(K4: −4.8e-3). 가까운 비교 전에는 메시를 세분하십시오.
- **기본 메시는 컴퓨터마다 조금 다를 수 있습니다.** meshine은 세분 점을 외접원 반지름이 큰 것부터 받아들이고, 반지름이 같은
  점은 NumPy의 quicksort로 정렬하는데, 같은 값의 순서는 NumPy가 쓰는 CPU 명령(AVX-512 또는 AVX2)에 따라 달라집니다. 그러면 같은
  입력에서도 노드 몇 개가 옮겨진 메시가 나오고 n_eff가 1e-5~1e-4 자리에서 달라질 수 있습니다: K2의 코어 모드는 AVX-512에서
  2.43931663, AVX2 디스패치에서 2.43929738(−1.93e-5)이고, 다른 동점 순서에서는 최대 1.5e-4 움직였습니다. 한 컴퓨터에서의 결과는
  재현됩니다. 다른 컴퓨터의 값을 이 수준에서 비교하려면 먼저 메시를 세분하십시오.

### 닫힌 창의 Search near n_eff

C2부터 페이지가 [닫힌 창 탐색](#닫힌-창-탐색-문서optical-shapes-v10)을 제공합니다.

- **Modes to return.** *Closed window (PEC)*를 고르면 **Physics › Optical modes**에 선택 하나, **Modes to return**이
  있습니다: 라디오 **Highest n_eff above 1.45**(기본값)와, 필드 **n_eff to search near**(소수 3자리, 기본값은 (n_max +
  1.444)/2를 0.01로 반올림한 값: 실리콘이면 2.460)가 뒤따르는 라디오 **Nearest to n_eff**입니다. round 22(V1)부터 필드는 늘
  쓸 수 있고, 필드에 굴절률을 입력하면 Nearest to n_eff가 선택됩니다. 그 전에는 체크 상자 *Search near n_eff*가 따로 있는 필드
  *Search near n_eff (closed window)*를 켰는데, 시험자 다섯 중 넷이 필드부터 건드렸습니다. 뜻은 상자의 뜻 그대로입니다:
  Highest는 상자를 끈 것, Nearest는 켠 것이며 문서, capabilities, 세션은 바뀌지 않습니다. 도움말은 “Highest n_eff above
  1.45: the modes of highest n_eff. Nearest to n_eff: the modes nearest the index in the field, listed by n_eff, highest
  first; modes at or below 1.45 are left out. Typing an index selects Nearest to n_eff. Closed and open values differ:
  refine the mesh before a close comparison.”입니다. Messages에는 *Modes to return: nearest to n_eff 2.460 in the closed
  window. The next run returns the modes nearest it.* 또는 *Modes to return: highest n_eff above 1.45. The next run returns
  the modes of highest n_eff.*가 나오고, 보관된 실행이 새 입력을 가지면 *No need to run: Run N already has these results.*가
  이어집니다. 설계 범위 밖 굴절률은 그 메시지와 함께 거절되고 선택은 그대로입니다. Highest가 선택된 동안 입력한 굴절률은
  메모리에만 남습니다. 형상이 창 가장자리에 닿아도 기본값은 Highest입니다. 이 선택은 모델과
  함께 저장되고([버전 10](#입력-파일의-닫힌-창-검색버전-10)), **Undo**와 **Redo**가 다룹니다.
- **바로 가기.** 닫힌 실행의 가장자리 안내 아래 round 18 행에는 **Use Open boundary**와, C2부터 C0의 *Set Modes to find to 4*
  대신 **Set search near 2.46 · 4 modes**(round 22 V5 전에는 *Search near 2.46 · 4 modes*)가 있습니다: 설계의 기본 목표로
  Nearest to n_eff를 고르고 Modes to find를 4로 정하며 *… Modes to find set to 4. Press Run study to compute.*라고 알리고
  아무것도 실행하지 않습니다. 입력이 이미 둘 다 그렇다면 나오지 않습니다. 보관된 실행이 이 입력을 가지면 마지막 문장 자리에 *No
  need to run: Run N already has these results.*가 옵니다. 등록된 모든 변형에서 모드 4개로 기판
  위 스트립의 코어 모드에 닿습니다([K7](#닫힌-창-탐색-문서optical-shapes-v10)).
- **실행 전**(round 22, V2). Highest n_eff above 1.45를 고른 닫힌 창에서, 창 가장자리에 닿는 형상의 굴절률이 닿지 않는
  형상들의 가장 높은 굴절률 이상이면, Physics › Optical modes(Modes to return 위)가 형상 이름으로 *Substrate touches the window
  edge and its index is as high as Core's: in a closed window its slab modes come first.*라고 말하고, Run study 옆 계획 줄은
  계획 아래 한 행에 짧은 형태 *Substrate touches the window edge: in a closed window its slab modes come first.*를 보입니다(round
  23, E1; 전체 문장은 title). 이 행은 잘리지 않습니다: 문구는 줄바꿈되고, 버튼이 옆에 들어가지 않으면 버튼만 다음 줄로 가며,
  Run study 옆 상자가 그만큼 커집니다(round 23 전에는 상자에 맞게 잘려서 테스터 다섯 중 넷이 title이나 패널을 봐야 읽었습니다.
  1440 × 900과 390 × 844에서 확인). 두 곳 모두 **Set search near 2.46 · 4 modes**(바로 가기와 같은 목표 어림값,
  (n_max + 1.444)/2)와 **Use Open boundary**를 둡니다. 둘 다 입력만 정하고 아무것도 실행하지 않습니다. 바로 가기의 모드 4개는 닫힌 창의 검색을 위한 것입니다(round 29, L1): Modes to find의 마지막 변경이 바로 가기였고 그다음 바깥 경계를 Open boundary로 바꾸면, Modes to find는 바로 가기 전의 개수로 돌아가고 Messages가 경계 문장 뒤에 *Modes to find back to 2: 4 was for the closed window's search near 2.46.*이라고 알립니다. round 35(L4)부터 다음 알림이 Messages 줄을 바꾸므로, 같은 이유가 Physics › Optical modes의 **Modes to find** 칸 아래에도 *Back to 2 with Open boundary: 4 was for the closed window's search near 2.46.*으로 남습니다. 이 안내는 다음 실행이 시작되거나 Modes to find나 바깥 경계가 다시 바뀔 때(직접 입력, Undo, Redo, Use this run's inputs, 새 모델이나 파일)까지 남습니다. 대화 상자의 **Set search near 2.46 · 4 modes and run**도 같습니다: 그것이 만든 닫힌 창 실행 뒤에도 바로 가기의 개수를 기억하므로, 그다음 Open boundary는 문장과 안내와 함께 2로 되돌립니다. 이것은 따로 하나의 편집이므로 Undo는 Open boundary를 그대로 둔 채 4를 돌려줍니다. 바로 가기 뒤에 Modes to find를 손으로 바꿨거나, 이미 4였거나, Undo, Redo, 새 입력 뒤에는 아무것도 바뀌지 않으며, 닫힌 창으로 되돌려도 바뀌지 않습니다. Nearest to n_eff나 Open
  boundary를 고르면 경고가 사라집니다. 경고가 보이는 동안 **Run study**는 실행 전에 한 번 묻습니다(round 27, D2). 대화상자
  *Slab modes first*: *Substrate touches the window edge, so a closed-window run returns its slab modes first. Search near the
  core instead?*와 **Set search near 2.46 · 4 modes and run**(경고의 바로 가기를 정한 뒤 실행), **Run as set**(묻지 않았을 때와
  같은 실행: 같은 문서, 값, 기록), **Cancel**(Escape도 같음, 아무것도 실행하지 않음). round 28(G3)부터, 바로 가기의 결과를 이미 가진 실행이 있으면(Nearest to n_eff 2.46, Modes to find 4와 나머지 현재 입력: 패널 버튼의 *No need to run*과 같은 규칙) 첫 버튼은 **Set search near 2.46 · 4 modes · show Run 6**입니다: 바로 가기의 입력을 패널 버튼의 메시지와 함께 정하고, 사본을 실행하지 않고 Results에 Run 6을 보여 줍니다. Run as set과 Cancel은 그대로입니다. 초점은 첫 버튼에서 시작합니다. 형상, 경계,
  Modes to return이 바뀐 뒤에만 다시 묻고(바꿨다 되돌린 것도 바뀐 것), 그 밖에는 Run study가 곧바로 그대로 실행합니다. 풀이 없는 형상과 재료 점검입니다: 형상의 경계가 창에 닿으면 가장자리에 닿는 것이고, 이름은
  가장자리에 닿는 형상 중 굴절률이 가장 높은 것과 닿지 않는 형상 중 가장 높은 것(같으면 앞의 것)이며, 가장자리에 닿는 형상이 없거나
  모든 형상이 닿으면 경고하지 않습니다. 결과 쪽 가장자리 안내는 그대로이고, 닫힌 탐색의 기본값은 계속 Highest입니다. 한계:
  Studio는 1550 nm 표(physmat)로 비교합니다. 열 가지 재료는 1400–1700 nm의 모든 파장에서 같은 순서이고 같은 값이 없으므로
  (`tests/simcase/test_studio_round22.py`) 실행 파장에서도 판단이 같습니다. 겹친 형상은 뒤 형상이 가리는 부분을 따지지 않고
  그려진 대로 비교합니다.
- **실행.** Nearest to n_eff를 고른 실행은 `target_effective_index`를 쓰고 capabilities v10을 적습니다. Studio는 Re n_eff가 1.45보다 큰
  모드만 보관합니다(결정 A1): 표 위 줄은 늘 *Found k of M modes near n_eff 2.46, above n = 1.45.*(M: Modes to find)이고, 엔진이
  그 아래 모드를 돌려주었으면 표 아래 안내가 *1 mode at or below n = 1.45 was left out.*라고 말합니다(템플릿 @2.46, 모드 4개:
  2.44257822, 1.76989777, 1.49297336을 싣고 1.39191472를 뺌). 모드는 엔진의 순서(Re n_eff 내림차순)를 지킵니다.
- **코어 모드.** 형상이 창 가장자리에 닿는, Search near n_eff를 쓴 닫힌 실행에서 가장자리에 닿지 않는 한 형상 안 |E|² 몫(가장자리
  안내의 몫)이 0.5보다 큰 모드에는 안내 행 *Mode 2 is the core mode: 64 % of |E|² is in Core, which does not touch the window
  edge.*가 붙습니다(기판 위 스트립 @2.46, 모드 2개; 모드 4개면 3번째). 이 몫은 Studio의 가중치 없는 |E|² 몫이고, 같은 모드의
  엔진 에너지 비율(가둠 인자)은 0.91입니다.
- **문구.** Run study 옆 계획 줄은 *Closed window · near n_eff 2.46 · 2 modes*(round 28 G2부터 Modes to find와 함께), 다음 실행 입력은 *· search near 2.46*으로 끝나며, 실행
  목록, Compare 선택 목록과 제목, 상태 표시줄은 목표 없는 닫힌 실행의 *closed* 자리에 *closed near 2.46*을 씁니다.
- **실행과 파일.** 실행 설정에 목표가 남습니다: adapter `optical-shapes-v10`, `mode_count` 뒤의 `search_target`. 세션(그리고
  프로젝트 파일의 작업 공간 항목)은 그런 실행이 보관되어 있거나 입력이 목표를 담을 때만 **버전 11**로, 아니면 버전 10, 9, 7로 바이트까지 같게
  씁니다(main 13f07f4와 비교). 버전 11은 1.45 이하 모드가 있는 목표 실행을 거절하고, 버전 10까지 읽는 Studio는 *This session
  file is version 11, newer than this Studio reads (versions 6–10). Open it in a newer Studio.*로 거절합니다. study 서명에
  목표가 들어가므로 목표를 바꾸거나 끄면 실행이 필요하고, 같은 목표일 때만 *No need to run*이 나옵니다.
- **모델과 함께 저장.** 입력 버전 10 전에는 Modes to return과 목표가 모델 파일과 브라우저 초안에 들어가지 않았고 Undo도
  이를 바꾸지 않았습니다. 그때 쓴 파일에는 선택이 없으므로 Highest로 열립니다. 다시 연 세션의 실행은 목표를 지킵니다. 닫힌
  목표 실행에서 **Use this run's inputs**를 누르면 실행의 목표로 Nearest to n_eff가 선택되고(*… Modes to return highest
  n_eff → nearest to 2.46 …*) *No need to run*이 다시 성립합니다. 그 메시지는 *The next run uses them; Undo takes them
  back.*으로 끝납니다.
- 검사: `tests/simcase/studio_closed_target_page.cjs`(K9, K10, K12, K13과 대기 작업), `tests/simcase/test_studio_closed_target.py`
  (엔진 장의 K12), 작업 공간 브라우저 검사의 CW 단계.

### 광학 작업 공간의 열린 경계

슬라이스 P2부터 페이지는 [optical-shapes-v9](#열린-경계-문서optical-shapes-v9)의 열린 경계를 제공합니다.
이를 쓰면 실행의 손실에 창 밖으로의 누설이 포함됩니다.

**선택.**

- **Physics › Optical modes**에 *Outer boundary: Closed window (PEC) / Open boundary (PML)*가 있습니다.
  기본값은 Closed입니다. 도움말은 “Open boundary adds an absorbing layer (PML) outside the window, so
  light that leaves the window is lost. Loss then includes leakage. Shapes touching an open edge
  continue through the layer.”입니다. round 20부터 그 옆의 *Optical adapter scope* 안내는 어느 쪽을 골랐든 두 경계를
  모두 밝힙니다: *3 × 2.4 µm window, closed (PEC edges) or with an open boundary (PML 1 µm outside the open edges, PEC
  on the closed ones)*(닫힌 창일 때는 Open boundary 선택 옆에서 *PEC outer edges*라고 적었음).
- 이 선택은 Modes to find처럼 각 실행에 함께 보존되는 물리 설정입니다.
- Open이면 모든 변이 열립니다. **Geometry › Boundaries**에서 각 변을 다시 닫을 수 있습니다. 열린 변은
  *Optical left boundary · Open (PML)*로 읽히고, **Close this edge** 스위치로 닫거나 다시 엽니다. 닫힌
  변은 이전처럼(PEC) 읽힙니다. 모든 변이 닫히면 실행은 닫힌 창입니다.
- **Also compute group index**는 Open에서도 쓸 수 있습니다(slice P3). 이때 엔진의 n_g는 복소수이며,
  n_g 열은 Re n_g를 보입니다([모드 식별](#열린-경계의-모드-식별) 참조).

**매개변수.**

- PML 두께는 1 µm이며 읽기 전용 *PML 1 µm*로 보입니다. 두께 입력란은 없습니다.
- 강도 3, 차수 2, 최소 물리 비율 0.5는 고정이며 *Details*에 나열됩니다: *… · 32 candidates searched near
  n_eff, 16 near the second index*.
- **Search near n_eff**는 고칠 수 있습니다. 기본값은 1550 nm에서 (n_max + n_SiO2)/2를 0.01로 반올림한
  값입니다(실리콘이면 2.46, *2.460*으로 표시). 고친 값은 소수 셋째 자리로 보존되며 보이는 값이 그대로
  보내집니다. 1.45와 n_max 사이(양 끝 제외)여야 합니다.
- 두 번째 목표는 그 옆에 글로 보이며 고칠 수 없고, 보이는 목표를 따릅니다: *Also searches near 1.95, for
  modes close to the silica index.* (2.20 → 1.82). 도움말은 “Studio searches for modes near this index and
  near a second index halfway to the silica index (1.95). Modes are listed by n_eff, highest first. The default is
  halfway between the core and silica indices: (n_core + 1.444)/2.”입니다(round 18: 2.46이 어디서 오는지). 검색이 하나일 때도
  도움말은 기본값에 관한 같은 문장(*…: (n_core + 1.444)/2, rounded to 0.01.*)으로 끝납니다.
- 1.466 미만이면 검색은 하나입니다. 두 번째 목표는 보이지 않고 도움말은 P2의 문장(목표 하나로는 그로부터
  먼 모드, 특히 클래딩 굴절률 근처의 모드를 놓칠 수 있음)을 유지합니다.

**Study와 그림.**

- Study는 *Open boundary · PML 1 µm · searches near 2.46 and 1.95*(1.466 미만이면 *search near 1.465*)와
  선택 사항 **Also check the PML (N more solves)**(기본 꺼짐, N = Modes to find)를 보입니다. 두 검색의
  문구에서 목표는 소수 셋째 자리에서 끝의 0 하나를 뺀 값(2.46, 2.455, 2.50)이고 t_low는 소수 둘째
  자리입니다.
- 그림은 열린 변마다 창 밖에 *PML 1 µm* 라벨이 붙은 회색 띠를 그립니다. 창이 보이도록 띠는 1 µm보다
  좁게 그립니다. 단면 문구는 “… · open boundary (PML 1 µm) on N edges”로 끝납니다.

**열린 실행의 결과.**

- 표 제목은 *Modes (open boundary, PML 1 µm)*입니다. 손실 열은 **Loss (dB/cm)**이며, 도움말은 “Material
  absorption (k) and leakage into the PML of the open boundary”입니다.
- 손실은 같은 식(dB/cm = 20 · log10(e) · k0 · Im n_eff / 100)으로 유효숫자 4자리입니다(*29.15 dB/cm*). 숫자
  칸의 도움말은 측정한 메시 오차를 덧붙입니다: “At the default mesh this loss is about 3 % above the
  converged value (TE-like +2.8 %, TM-like +1.8 % on a strip over a substrate).”
- 0.01 dB/cm 미만이면 칸은 **< 0.01 dB/cm**입니다. 음의 Im n_eff와 엔진이 `numerically_unresolved`로
  표시한 값도 여기에 듭니다. 도움말은 “Below what this open boundary resolves for a 3 × 2.4 µm window
  (0.01 dB/cm). The mode does not leak measurably here.”입니다. Im n_eff가 없는 모드는 “—”입니다.
- 음의 Im n_eff로 |손실|이 0.01 dB/cm 이상이면 **not resolved (|loss| < X dB/cm)**로 읽히며, X는 |손실|을
  유효숫자 2자리로 올림한 값입니다(1550 nm에서 Im n_eff −2.67e-7, 0.094 dB/cm는 *not resolved (|loss| <
  0.095 dB/cm)*). 도움말은 “The solve gives a small negative Im n_eff within the PML's numerical noise; the
  loss is below about X dB/cm.”입니다. 음의 Im을 모두 *< 0.01 dB/cm*로 쓰던 P2의 규칙(V14)을 바꾼 것으로,
  엔진이 이런 모드를 PML의 한계 안에서 손실 없는 모드로 받아들일 수 있기 때문입니다. 0.01 dB/cm 미만의
  음의 Im은 *< 0.01 dB/cm*를 유지합니다.
- n_eff는 닫힌 실행처럼 Re를 보이고 Im을 유효숫자 3자리로 덧붙입니다: *2.44126325 + 8.28e-5i*.
- Polarization과 A_eff는 PML을 뺀 3 × 2.4 µm 물리 창에서 계산합니다. n_g는 Re n_g를 보입니다.
  [모드 식별](#열린-경계의-모드-식별)을 보세요.
- 표 아래 안내에 “Leakage depends on what lies outside the window: shapes touching an open edge
  continue through the PML.”이 붙습니다. 닫힌 실행의 안내에는 “For leakage, choose Open boundary in
  Physics › Optical modes.”가 붙습니다.
- 찾은 개수 줄은 늘 보입니다: *Found 2 of 2 modes near n_eff 2.46 and 1.95 (Studio's second search, halfway to
  the silica index). Move Search near n_eff to find other modes.*(round 27, D3: 두 번째 목표가 무엇인지 밝힘. 1.45 위 모드가
  없는 결과도 같은 말로 *No mode above n = 1.45 was found near n_eff 2.46 and 1.95 (Studio's second search, …). …*라고 함). 검색이 하나인 실행(1.466 미만, 또는 slice P2의 실행)은 이전처럼 *Found 2 of 2 modes near
  n_eff 2.460. Move Search near n_eff (Physics › Optical modes) to find other modes.*로 읽힙니다.
- Studio는 엔진의 모드 가운데 Re n_eff가 1.45보다 큰 것만 남깁니다.
- **Other candidates (n) — not shown as modes**는 탐색했지만 보이지 않는 후보마다 n_eff, 물리 비율, 이유를
  나열합니다. 이유는 *Mostly in the PML (a PML mode)*, *Gains power (not a passive mode)*, *Not converged
  (residual above 1e-8)*, *Beyond the modes asked for*, *Below the silica index (cladding radiation)*입니다.
  이 행에는 장 보기가 없습니다.
- 두 검색에서는 표에 **Search** 열(*near 2.46*, *near 1.95*)이 더해집니다. 두 번째 검색의 후보가 첫
  검색의 후보를 되풀이하면(엔진의 `duplicate_of`) 나열하지 않고 제목에서 셉니다: *Other candidates (41) —
  not shown as modes · 3 found by both searches*.
- 장 보기, 그 색 척도, 선 프로파일은 물리 창만 씁니다. 엔진은 열린 실행의 장을 그 안의 최대 |E|로
  정규화합니다(`physical_max_centroid_magnitude`).

**PML 점검.**

- 선택 사항이 켜져 있으면 Studio는 실행의 문서를 찾은 모드마다 한 번씩 다시 풉니다: PML 강도 6, 후보 16개,
  Search near n_eff는 그 모드의 Re n_eff(소수 여섯째 자리). 메시는 절점까지 같습니다. 점검은 한 번만
  검색합니다: 실행의 두 번째 검색은 빼므로 점검 문서는 slice P2의 문서와 바이트 단위로 같습니다.
- 이 풀이들의 후보를 모읍니다. 각 모드는 가장 가까운 적격 후보와 짝지어집니다. 적격 후보는 엔진 필터를
  통과하고(선택됨, 또는 개수를 넘어서만 제외됨) Re > 1.45인 후보입니다. 짝은 |Δn_eff| ≤ 2e-3일 때
  받아들입니다.
- |ΔRe| ≤ 5e-4이고 손실 변화가 max(2 %, 0.01 dB/cm) 이하이면 그 모드는 PML에 무관합니다.
- 표시 하한 아래에서는 점검 풀이가 아주 작은 손실에 실행의 풀이보다 큰 잔차를 남깁니다. 모드의 칸이
  *< 0.01 dB/cm*이고 점검 손실이 0.05 dB/cm 미만이면 점검은 판정하지 않습니다. 분해된 누설이 없다고만 말할
  뿐, 무관함을 보증하지 않습니다.
- 그러면 **PML check** 열은 다음 가운데 하나입니다.
  - *PML check: loss changes 0.016 %*(0.1 % 미만은 유효숫자 2자리);
  - **Depends on the PML**: *loss changes 12 %*(또는 *Re n_eff changes 7.0e-4*). 손실 칸은 기울임꼴이며,
    도움말은 “This loss changes with the PML; it is not a converged leakage loss.”입니다;
  - *PML check: no leakage resolved (both solves below 0.05 dB/cm)*(기울임꼴 없음);
  - *Not found in the check solve*. 도움말은 “The check solve did not find this mode near the search
    value; this does not by itself mean the mode depends on the PML.”입니다.
- 하한 아래이지만 점검 손실이 0.05 dB/cm 이상인 모드는 *Depends on the PML* 그대로입니다. 하한이 PML에 따라
  움직이기 때문입니다.
- 엔진의 `stability: "not_checked"`는 각 풀이에 그대로 참이며, 점검은 실행에 기록됩니다(`pml_check`). 점검은
  모든 풀이가 끝나야 저장됩니다. 페이지를 다시 불러오기 전에 끝난 풀이는 보존되지 않으므로, 그 점검은
  불완전하여 저장되지 않습니다.
- **점검을 고른 방법.** 점검 풀이 하나(강도 6, 실행의 목표 근처 후보 32개)는 템플릿과 누설 사례의 TM-like
  모드를 놓쳤습니다. 후보 64개로도 놓쳤습니다: 개수가 아니라 목표가 결정합니다. 엔진 수준, 한 스레드, 느리지
  않은 테스트 묶음이 함께 돌 때 잰 값입니다(시간은 상대 비교용).

  | 점검 | 템플릿 | 누설 사례 | 모든 모드를 다시 찾음 |
  |---|---|---|---|
  | 풀이 하나, 목표 근처 후보 32개 | 2.8 s | 35.4 s | 아니오(TM-like 놓침) |
  | 풀이 하나, 후보 64개 | 5.2 s | 91.8 s | 아니오 |
  | 모드마다 그 Re에서 풀이 하나, 후보 32개 | 5.0 s | 64.5 s | 예 |
  | 모드마다 그 Re에서 풀이 하나, 후보 16개(채택) | 2.6 s | 43.8 s | 예 |

  첫 풀이는 3.5 s와 36.3 s였습니다.
- **실패한 등록 결과.** 모드별 점검에서 템플릿의 TM-like 모드는 PML에 무관하다고 등록했습니다. 손실이
  0.00480에서 0.01706 dB/cm로 바뀌어 “Depends on the PML: loss changes 256 %”로 읽혔습니다. 하한 아래 손실
  규칙은 그 결과 뒤에 더했습니다. 측정 전에 등록한 대로 700 × 300 nm 템플릿 코어, 모드 4개에서 확인했습니다:
  모든 모드가 하한 아래이고 점검 손실은 많아야 0.00026 dB/cm입니다.
- 점검을 켠 결과:
  - 템플릿: 두 모드 모두 *no leakage resolved*;
  - 누설 사례: TE-like 29.1528 → 29.1517 dB/cm(*loss changes 0.0038 %*), TM-like 1005.96 → 1005.80 dB/cm
    (*0.016 %*), 둘 다 PML에 무관.

**Compare.**

- 각 쪽의 손실 머리글은 도움말에서 그 실행을 따르고(*Loss A (dB/cm)*: 흡수만, *Loss B (dB/cm)*: 누설 포함), 묶음은 둘째 줄 없이 *Loss (dB/cm)*입니다.
- 둘이 다르면 안내 “A counts material absorption only; B also counts leakage. Their difference is not a
  leakage loss.”가 붙습니다.
- 열린 실행이 있으면 표 위 줄이 각 실행을 *(closed)* 또는 *(open, PML 1 µm)*로 부릅니다.
- 열린 실행과의 짝짓기가 켜집니다(slice P3). 두 실행의 물리 창이 겹치는 영역 위 공통 격자에서 장을
  비교합니다. 짝지은 행은 머리글에 실행 이름을 적습니다. 예: *A · Run 1 (closed)*, *B · Run 2 (open,
  PML 1 µm)*. slice P2에서는 꺼져 있었습니다. 블라인드 점검 V13(닫힌 실행 대 열린 실행, η ≥ 0.99)이
  TE-like η = 0.9903, TM-like η = 0.9875로 실패했기 때문입니다. 진단과 그 점검을 대신한 점검은
  [모드 식별](#열린-경계의-모드-식별)에 있습니다.

**파일.**

- Open을 고른 모델 파일은 입력 버전 9입니다. 버전 8에 `model.openBoundary {edges: {left, right, bottom,
  top}: "open" | "closed", target}`을 더한 것이며, `target`(Search near n_eff, 소수 셋째 자리)은 고쳤을
  때만 씁니다.
- Open이 아니면 파일은 이전처럼 버전 7 또는 8을 바이트 그대로 씁니다. 슬라이스 P2 이전의 Studio 4b58fb7은
  버전 9 입력 파일을 *Unsupported model file format or version.*으로 거부합니다.
- 실행에 열린 경계가 있거나 입력이 Open을 고르면(입력 버전 9) 세션은 **버전 10**으로 씁니다. 그렇지 않으면
  이전처럼 버전 9 또는 7을 바이트 그대로 씁니다(입력에 [닫힌 창 검색](#입력-파일의-닫힌-창-검색버전-10)이 있으면 11).
- 버전 10은 버전 9에 `optical-shapes-v9` 실행을 더한 것입니다. 그 `settings`에는 `adapter
  "optical-shapes-v9"`, `boundary "PML"`, `pml {"thickness": "1000 nm", "open_edges": [...], "target":
  "2.460"}`이 들어갑니다.
- 이런 실행은 엔진의 탐색 후보 기록 `open_boundary`도 보존하고, 점검을 했다면 `pml_check
  {"pml_strength": 6, "paired": [모드마다 {"re", "im"} 또는 null]}`도 보존합니다. 다이제스트는 둘 다
  포함합니다.
- slice T2는 settings도 파일 버전도 바꾸지 않습니다. 두 검색의 실행은 엔진의 기록
  `openphysics.pml-candidates/3`을 보존하며, 그 `searches`는 정확히 실행의 목표 근처 32개와 그 t_low 근처
  16개여야 합니다. 다른 /3 기록은 잘못된 열린 경계 기록으로 거부합니다. 기록이 /2인 실행(검색 하나:
  slice P2의 실행이나 1.466 미만의 목표)은 이전 문구 그대로 읽힙니다. slice T2 이전에 쓴 버전 10 파일은
  같은 값과 문구로 열리고, **Use this run's inputs** 다음의 실행은 두 검색의 문서를 만듭니다. 연구 서명은
  바뀌지 않으므로 그런 실행은 여전히 현재 입력으로 만든 실행으로 읽힙니다.
- 그 장은 위의 정규화를 따른다고 봅니다.
- **물리 창의 장만.** 열린 실행은 물리 창과 만나는 삼각형에 창의 긴 변의 1/150인 얇은 여유를 더해
  보존하므로 창 가장자리의 그림은 바뀌지 않습니다. 그 밖의 PML은 보존하지 않습니다. (장 보기는 창으로
  안티앨리어싱하여 자르므로, 창 바로 밖의 삼각형도 일부 덮는 가장자리 픽셀에 색을 더합니다. 3 × 2.4 µm 창에서
  20 nm인 이 여유는 그림이 그 변에 장치 픽셀 150개 이상을 쓰면 그 픽셀들을 덮으며, Results와 Compare는 늘
  그렇습니다.) 판정은 저장된 미터 좌표에서 경계를 포함한 분리축 판정이고, 삼각형은 엔진의 순서를 지키며,
  절점은 처음 쓰인 순서로 번호를 다시 매기고, 좌표와 표본 값은 하나도 바뀌지 않습니다. T16 실행(기판 위
  스트립, 네 변이 열림)은 삼각형 40,658개 중 12,253개를 보존합니다. 중심이 창 안에 있는 삼각형은 모두 그 안에 있으므로 물리 창, TE 비율,
  유효 면적, 짝짓기, 장 보기와 탐침은 전체 표본일 때와 같은 값을 읽습니다. **Export this run**의 실행 파일도
  같은 표본을 담고, 그 메시지가 그렇게 밝힙니다. 파일(세션, 프로젝트, 복구, 실행 파일)에서 읽은 실행은
  잘라 내지 않습니다: 이 변경 전에 쓴 파일은 전체 표본을 그대로 두고 바이트 단위로 같게 다시 씁니다.
  올바른 `physical_bounds`가 없는 실행은 표본을 모두 보존합니다. 한 작업의 두 사본(전체 표본과 잘라 낸
  표본)은 창 위의 표본이 같으면 같은 결과입니다. 파일 버전은 10 그대로이고 키는 더하지 않습니다.
- **모드가 놓인 곳(round 25, A4).** 열린 실행의 모드 표에도 닫힌 창의 안내 행이 붙습니다. 문턱(몫 0.5 초과, 창
  가장자리에 닿는 형상이면 닿는 변에서 300 nm 안에 |E|²의 0.01 이상)과 형상의 겹침 순서는 같고, 물리 창 위에서만
  잽니다: 중심이 3 × 2.4 µm 창 안에 있는 삼각형만 세므로, (예전 파일에서 읽은 실행에 남은) PML은 몫에도 그 합에도
  들지 않습니다. 코어 모드는 *Mode 3 is the core mode: 64 % of |E|² in the window (PML excluded) is in Core, which does not
  touch the window edge.*, 열린 변에 닿는 형상에 주로 있는 모드는 *Mode 2 is mostly in Substrate (93 % of |E|² in the window,
  PML excluded), which continues into the PML at the open window edge.*, 열린 실행의 닫힌 변이면 *…, which touches the closed
  bottom edge; its n_eff depends on that closed edge. Open it in Geometry › Boundaries to leave it open.*(둘 이상이면 *… bottom
  and left edges; … those closed edges. Open them …*)입니다. 이 말은 |E|²가 놓인 곳만 말합니다. 모드가 샐 수 있는지는
  그 뒤에 이어지는 [도파/누설](#열린-경계-모드의-도파누설) 문구가 말합니다. Compare의 가장자리 안내 줄과 짝 없음 이유는
  닫힌 창에만 씁니다.
- **도파 또는 누설(열린 경계 모드 안내).** 열린 실행의 모드마다 문장이 하나 더 붙습니다. 영역 안내가 있으면 같은
  안내 안에서 그 뒤에, 없으면 따로 된 안내 행으로 붙습니다. [열린 경계 모드의 도파/누설](#열린-경계-모드의-도파누설)을
  보세요.
- slice P3: 새 열린 실행은 엔진의 `te_polarization_fraction`과 `effective_area`(물리 창)도 보존합니다.
  군굴절률을 켜면 `group_index`를 `{"re", "im"}`로, `group_index_method`와 함께 보존합니다. 닫힌 실행의
  `group_index`는 목록 그대로입니다. slice P2가 쓴 실행에는 이 키들이 없습니다. Studio는 그 실행의 TE
  비율과 유효 면적을 저장된 장으로, `open_boundary.physical_bounds`가 주는 창에서 계산하고, 실행은
  그대로 저장합니다.
- [프로젝트 파일](#프로젝트-파일)은 이런 세션을 작업 공간 항목으로 담습니다: 그 reader는 버전 6, 7, 9, 10의 광학 세션을 받습니다(지금은 6, 7, 9–14, 16).
- 버전 9 세션은 버전 9 입력을 담지 않습니다. Studio 4b58fb7은 버전 10 파일을 *This session file is version
  10, newer than this Studio reads (versions 6–9). Open it in a newer Studio.*로 거부합니다. 다중물리
  세션은 버전 8 그대로입니다.

**서버.** 작업 공간 요청은 `pml_strength` 3과 후보 32개(실행), 또는 6과 후보 16개(점검 풀이)를 담습니다.
점검 풀이는 모드를 겨누므로 목표는 1.45보다 큰 어떤 값이든 됩니다. 그 밖의 것은 이름을 밝혀 거부합니다:
“A PML check request (strength 6) searches 16 candidates, and a run (strength 3) searches 32.” 또는 열린
경계 문구. `/api/workspace/capabilities/v9`는 `pml_check_strength` 6과 `pml_check_search_mode_count` 16을
나열합니다. 이는 P1의 계약을 바꿉니다: P1은 강도 6과 32가 아닌 후보 수를 거부했습니다.

**검증**(Linux, Python 3.12, Node 22, 브라우저 점검 `tools/studio_browser/studio_workspace_browser.mjs`의
OB 단계):

- 템플릿, 모든 변 열림: 등록한 대로 두 손실 칸 모두 *< 0.01 dB/cm*(엔진은 TE-like Im n_eff −5.1e-12,
  `numerically_unresolved`, TM-like 1.36e-8, 0.0048 dB/cm를 줌). 다른 후보는 30개입니다;
- Geometry에서 만든 누설 사례(코어 아래 x −1500, y −1200, 3000 × 700 nm의 실리콘 기판, BOX 500 nm, 모든 변
  열림): 그 문서는 P1의 기판 위 스트립과 바이트 그대로 같습니다. 측정한 Linux 컨테이너에서는 *2.44126325 +
  8.28e-5i* / *29.15 dB/cm*와 *1.77279036 + 2.86e-3i* / *1006 dB/cm*로 P1의 값을 보입니다.
  - 처음 등록한 대로 점검은 모든 플랫폼에서 이 문자열을 확인했습니다. 등록이 값이 플랫폼에 무관하다고 잘못
    가정했고, CI가 실패했습니다: ubuntu-24.04는 TE Re 2.44128662(ΔRe 2.3e-5), macos-15는 TE “29.18 dB/cm”
    (+0.10 %)와 Re 2.44113899를 보였습니다.
  - 그 결과 뒤에 다시 등록했습니다: 화면 문자열은 같은 기계에서 같은 문서를 `simcase.run`으로 푼 결과를 페이지의
    형식 함수로 쓴 문자열과 정확히 같아야 합니다. 문서의 바이트 일치 점검은 그대로입니다.
  - CI의 값:

    | 플랫폼 | TE-like | TM-like |
    |---|---|---|
    | ubuntu-24.04 | 2.44128662 + 8.28e-5i, 29.15 dB/cm | 1.77280379 + 2.86e-3i, 1006 dB/cm |
    | windows-2022 | 2.44128662 + 8.28e-5i, 29.15 dB/cm | 1.77280379 + 2.86e-3i, 1006 dB/cm |
    | macos-15 | 2.44113899 + 8.29e-5i, 29.18 dB/cm | 1.77278771 + 2.86e-3i, 1006 dB/cm |

    PML 점검 판정은 모든 플랫폼에서 같습니다. 차이(Re 1e-4, 손실 0.1 %)는 기본 메시 오차(약 3 %)보다 훨씬
    작습니다;
- 같은 사례에서 Search near n_eff 1.600, 모드 4개는 등록한 대로 클래딩 굴절률 근처 모드 *1.48642654 +
  7.92e-3i* / *2789 dB/cm*를 찾습니다.

### 열린 경계 모드의 도파/누설

열린 경계 실행의 모드마다, 실행이 이미 저장한 데이터(Re n_eff, 입력 도형, 열린 가장자리, 파장)로 그 모드가 샐 수
있는지 말하는 문장이 붙습니다. 장은 쓰지 않으므로 장을 압축했거나 뺀 실행도 똑같이 분류합니다. 세션, 프로젝트,
실행 기록은 바뀌지 않으며, 닫힌 실행에는 이런 문구가 없습니다(화면도 그대로입니다).

**규칙.** 열린 가장자리 너머에서는 구조가 가장자리의 법선 방향으로 바뀌지 않습니다. 그 가장자리를 따라 놓인
도형이 PML을 지나 이어지므로, 층은 가장자리의 재료 단면을 반무한으로 품습니다. 모드는 Re n_eff가 그 단면의 가장
높은 횡방향 차단 굴절률보다 낮을 때, 오직 그때 가장자리로 전력을 내보낼 수 있습니다. Studio는 단면을 풀지 않고,
실행 파장의 재료 굴절률(1400–1700 nm, 10 nm 간격의 고정된 physmat 표, 선형 보간, 모든 나노미터에서 physmat과
1e-4 이내)로 도형에서 두 경계를 읽습니다.

- n_hi(e): 가장자리 위의 가장 큰 굴절률(밀어 낸 단면, 도형이 덮지 않은 곳은 실리카, 그리고 층을 지나 이어지지
  않으면서 가장자리에 닿는 도형: 원의 현, 다각형의 꼭짓점). 차단 굴절률은 n_hi(e) 이하입니다.
- n_lo(e): 가장자리 너머의 반공간(가장자리 전체를 따라 한 재료)이나 사분공간(다른 쪽 가장자리도 열린 끝의 PML
  모서리: 거기서 두 가장자리를 따라 놓인 다각형, 없으면 실리카)을 채우는 재료의 가장 큰 굴절률. 차단 굴절률은
  n_lo(e) 이상이며, 둘 다 없으면 n_lo(e)는 −∞입니다.

x = Re n_eff, δ = 0.02로, 열린 가장자리들에 대해:

| 분류 | 조건 | 문구 |
|---|---|---|
| R로 누설 | 어떤 n_lo(e) > x + δ(그런 영역 R 모두, 굴절률이 높은 것부터) | *Mode 2 is a leaky mode: Re n_eff 1.773 is below the index of Substrate (3.478), which reaches the open window edge, so light can leak into Substrate. The loss shown is that leakage; it is part of this structure, not a fault of the solve.* |
| 도파 | 모든 n_hi(e) < x − δ | *Mode 1 is guided: Re n_eff 2.443 is above the index of every material at the open window edges (the highest is the silica background, 1.444), so it cannot leak. The loss shown is numerical (mesh and PML), not leakage.* |
| 판단 없음(층) | 둘 다 아니고, x + δ보다 높은 재료가 닫힌 모서리 사이의 층으로만 열린 가장자리에 닿음 | *Mode 1: Re n_eff 2.441 is below the index of Substrate (3.478), which reaches the open left and right edges only as a layer. Whether light can leak into it depends on that layer's own modes, which Studio does not compute; Studio does not say whether this mode is guided or leaky.* |
| 판단 없음(가까움) | 그 밖: x가 가장자리 굴절률과 δ 이내 | *Mode 3: Re n_eff 1.460 is within 0.02 of the index of the silica background (1.444) at the open window edge, closer than this solve resolves; Studio does not say whether it is guided or leaky.* |

|x − n| ≤ δ는 언제나 판단 없음 쪽입니다. Re n_eff와 굴절률은 소수 셋째 자리까지 보이고, 판단은 반올림하지 않은 값으로
합니다. δ는 측정한 Re n_eff 메시 오차의 최댓값(가장 거친 코어 메시 60 nm에서 1.3e-2 낮음; 거친 메시는 낮게
읽음)의 1.5배입니다. Studio의 재료 10종은 1400–1700 nm에서 손실이 없으므로, 도파 모드의 정확한 Im n_eff는 0이고
누설 모드의 손실은 누설입니다.

**자리.** 모드에 [영역 안내](#광학-작업-공간의-열린-경계)(코어 모드, 또는 창 가장자리에 닿는 형상에 주로 있는 모드)가
있으면 문장은 같은 안내 안에서 그 뒤에 이어지고, 첫머리를 바꿔 씁니다: *Mode 1 is the core mode: 64 % of |E|² in
the window (PML excluded) is in Core, which does not touch the window edge. It is a leaky mode: Re n_eff 2.441 is below
…*(*It is guided: …*, *Re n_eff … is within …*). 그렇지 않으면 그 모드 아래의 따로 된 안내 행입니다. 손실 열, PML
점검 열, 찾음 줄, Compare, 영역 안내의 말은 그대로입니다. *Depends on the PML* 옆의 *leaky*는 서로 맞습니다(통로는
있고, 손실 값은 수렴하지 않았음).

**검사.** 문구는 엔진의 [이득 경계](pml_modes.md#이득-경계) b = max(1e-10, 1e-2 f_pml) max(1, |Re n_eff|)로 손실과
맞춰 봅니다. f_pml은 그 모드 후보의 저장된 `pml_l2_fraction`입니다. Im n_eff > b인 도파 모드에는 문구가 없습니다(분류와
손실이 어긋나며, 틀린 말보다 말하지 않는 편이 낫습니다). Im n_eff ≤ b인 누설 모드는 첫 문장만 두고 *This solve
resolves no leakage loss.*로 끝납니다.

**말하지 않는 것.** *Guided*는 보이는 손실이 작다는 뜻이 아닙니다. 장이 PML에 닿는 차단 근처 도파 모드는 PML 잡음을
보일 수 있습니다(위 가장자리만 연 기판 위 스트립에서 0.80 dB/cm 측정, PML 점검에서 −0.65 dB/cm). *Leaky*는 손실이
수렴했다는 뜻(그것은 메시 세분화와 PML 점검이 말함)도, 결합이 강하다는 뜻도 아닙니다. 통로가 있어도 전력을 조금만,
대칭으로 보호된 속박 상태라면 전혀 나르지 않을 수 있습니다. 둘 다 |E|²가 놓인 곳은 말하지 않습니다. 복사 모드나
PML 모드 분류는 없습니다. 물리 비율 필터(0.5)가 PML이 대부분인 후보를 이미 걸러 내고, 저장된 비율로는 PML 모드와
물리 극을 가를 수 없습니다. PML 의존성은 PML 점검이 확인합니다.

**한계.**

- 1D 풀이가 아니라 경계입니다. 옆으로만 열린 가장자리에 닿는 층은 모드가 새더라도 판단 없음입니다(아래 가장자리를
  닫은 기판 위 스트립은 기판 층을 지나 옆으로 2.80 dB/cm 샙니다).
- 차단 근처: Studio는 Re 1.45보다 큰 모드를 싣고, Re 1.464까지의 모든 모드는 실리카와 δ 이내이므로 가장자리가 모두
  실리카인 실행에서는 *판단 없음(가까움)*입니다.
- δ는 측정한 메시 오차를 1.5배로 덮습니다. 측정이지 증명은 아닙니다.
- 경계는 두 편광에 같은 최대 굴절률을 쓰므로 TE만 또는 TM만의 통로 문턱을 가르지 않습니다(둘 다 n_hi 아래이므로
  *guided*는 그대로 성립).
- 사파이어, 니오브산리튬, 플루오린화마그네슘은 정상 굴절률의 등방성으로 풀고 규칙도 같은 굴절률을 씁니다. 풀이와는
  맞지만 실제 결정과는 맞지 않습니다.
- 닿기만 하는 원이나 꼭짓점은 층을 지나 이어지지 않는데도 n_hi에 들어가므로 *guided*를 *판단 없음*으로 바꿀 수만
  있습니다.
- 흡수하는 재료에는 다른 말과 검사의 흡수 추정이 필요합니다. 10종 중 이 대역에서 흡수하는 것은 없습니다.

**검증.** 구현 전에 설계 초안(main 2318e5f)에 미리 등록했고, 이 브랜치에서 Linux로 측정했습니다.

| 관문 | 사례 | 결과 |
|---|---|---|
| G1 | T16: 기판 위 스트립, 모든 가장자리 열림, 기본 목표(2.46과 1.95), 모드 4개 | 2.44126325 + 8.28e-5i, 1.77279036 + 2.86e-3i, 1.48642654 + 7.92e-3i: Substrate로 누설, 각 Im n_eff가 b(4.8e-6, 4.8e-5, 3.2e-4)보다 큼; 세 문구가 등록한 그대로, 모드 1은 코어 안내(64 %) 뒤: 통과 |
| G2 | 템플릿, 모든 가장자리 열림, 모드 2개; 1.600 근처 모드 4개 | 2.44290906, 1.76999578, 1.49230387 도파, 각각 b 이내: 통과 |
| G3 | 누설 슬랩, 왼쪽과 오른쪽 닫힘, 2.85 근처 | 2.84472916, 2.83267892 Substrate로 누설, b보다 큼: 통과 |
| G4 | 기판 위 스트립, 위 가장자리만 열림, 2.441, 1.773, 1.49 근처 단일 검색 | 2.44081333, 1.77075412, 1.48502123 도파, b 이내(마지막: Im 2.3e-6, b 1.2e-4): 통과 |
| G5 | 기판 위 스트립, 아래 가장자리 닫힘, 2.441과 1.773 근처 | 2.44110903, 1.77061893 판단 없음(층, 왼쪽과 오른쪽), 등록한 문구: 통과. 둘 다 샘(7.96e-6, 1.49e-4, b보다 큼). 경계로는 확인할 수 없음 |
| G6 | G1과 G2를 코어 메시 20, 60 nm로 | 같은 분류; 블라인드: 60 nm에서 T16 모드 3, 1.48211701 + 8.22e-3i, Substrate로 누설: 통과 |
| G7(블라인드) | G1을 1400, 1700 nm로 | 2.60967516, 1.99870109(1400 nm), 2.27114152, 1.62593635(1700 nm) Substrate로 누설: 통과 |
| G8 | G1–G5의 모든 모드 | 도파는 b 이내, 누설은 b보다 큼: 통과 |
| G9 | 세션 fixture의 모든 닫힌 실행(기록 98개) | 분류 문구 없음; 안내, 맵, 실행 기록 그대로: 통과 |
| G10 | 단위 사례(풀이 없음) | 통과 |

G1–G8은 느린 테스트 `tests/simcase/test_studio_mode_channel_gate.py`(G1–G5, G8)와
`test_studio_mode_channel_mesh.py`(G6, G7)로, CI에서 나머지 suite와 함께 돕니다. G9와 G10은
`tests/simcase/studio_mode_channel_page.cjs`와 `studio_mode_channel.cjs`입니다. 작업 공간 브라우저 검사는 누설 사례와
모드 8개 실행의 T16 안내, 템플릿의 도파 안내를 같은 기계에서 같은 문서를 푼 엔진 실행에 대한 페이지 모듈의 문구와
비교합니다. Re n_eff는 플랫폼 사이에 약 1e-4 다릅니다. 관문은 같은 기계의 풀이로 분류와 소수 셋째 자리 문구를
비교합니다.

### 열린 경계의 모드 식별

slice P3는 열린 실행에 TE 비율, 유효 면적, 군굴절률, Compare의 짝짓기를 줍니다. 모두 **물리 창**에서
정의합니다. 물리 창은 중심이 엔진의 `physical_bounds` 안에 있는 삼각형들, 즉 PML을 뺀 3 × 2.4 µm
창입니다. 그곳에서 저장된 중심 장은 물리적인 E입니다. 닫힌 실행의 물리 창은 창 전체이므로 닫힌 식과
값은 모두 그대로입니다.

- **Polarization**(f_TE)은 닫힌 식을 물리 창에서 합한 것입니다. 도움말은 “TE = share of |E_x|² in
  |E_x|² + |E_y|², x horizontal, over the 3 × 2.4 µm window, PML excluded”입니다.
- **A_eff**는 같은 삼각형들에서 구한 (Σ A_T |E|²)² / Σ A_T |E|⁴입니다. 도움말은 “Effective area over
  the 3 × 2.4 µm window, PML excluded. For a strongly leaking mode it depends on the window.”입니다.
- 엔진이 두 값을 씁니다(`mode_postprocessing`, `integration_region: "physical_window"`). Studio는
  엔진의 값을 쓰고, slice P2가 저장한 실행은 저장된 장으로 같은 수를 계산합니다. *Run details*가
  출처를 밝힙니다: “computed by the engine (or by Studio) from the saved field on the physical window
  (PML excluded)”.
- 열린 경계에서 **n_g**는 복소수이며 열은 Re n_g를 보입니다. 도움말에는 “With an open boundary n_eff
  and n_g are complex: Re n_g is shown; Im n_g …. At the default mesh n_g is about 5e-3 low in the
  slab check; the error comes from n_eff and shrinks when the core mesh is refined.”가 붙습니다. PML
  점검의 풀이에는 군굴절률을 넣지 않습니다.
- **Compare**는 열린 실행을 두 물리 창이 겹치는 영역에서 짝짓습니다. 열린 실행의 표본은 물리 창의
  삼각형에서만 씁니다.

**검증**(`tests/simcase/test_open_boundary_mode_identity.py`, V11은
`tests/simcase/test_open_boundary_group_index.py`; Linux, Python 3.12, BLAS 스레드 1개):

| 점검 | 경우와 기준 | 결과 |
|---|---|---|
| V9 | 템플릿 열린 실행 대 닫힌 실행, \|Δf_TE\| ≤ 1e-3 | 1.70e-4(TE-like 0.98166 → 0.98149), 1.5e-5(TM-like): 통과 |
| V9 | V1 막(TE, PEC 옆벽) × 1, ½, ¼: 1 − f_TE ≤ 1e-3이고 감소; 반으로 나눈 단계는 블라인드 | 5.70e-4, 2.76e-4, 1.08e-4: 통과 |
| V10 | 템플릿 열린 실행 대 닫힌 실행, 상대 ΔA_eff ≤ 1e-2 | 7.2e-4, 9.9e-5: 통과 |
| V12 | 같은 표본에서 Node의 Studio 식 대 엔진 식, 상대 ≤ 1e-12; 블라인드 | 템플릿(창 안 삼각형 4,557개 중 2,283개)과 기판 위 스트립(40,658개 중 11,591개)에서 ≤ 3.4e-15: 통과. 창은 풀이기 자신의 물리 마스크와 같음 |
| V13a | 열린 템플릿 대 바깥 변이 PEC인 같은 메시, η ≥ 0.9999 | 1 − 4e-14, 1 − 2e-11: 통과 |
| V13b | × 1의 템플릿 닫힌 실행 대 열린 실행, 두 모드가 각자의 짝과 짝지어짐(η ≥ 0.8, 여유 ≥ 0.1) | 0.99033, 0.98754: 통과 |
| V13c | TE-like 1 − η(닫힘, 열림)가 × 1, ½, ¼에서 감소 | 9.67e-3, 3.15e-3, 9.44e-4: 통과. TM-like(보고만, 판정 없음): 1.25e-2, 3.94e-3, 1.12e-3. [이득 경계](pml_modes.md#이득-경계) 전에는 × ½와 × ¼에서 열린 실행이 그 모드를 돌려주지 않았음(아래 한계 참고) |
| V11a | V1 막의 dn_eff/dλ0 대 refsol, × 1, ½, ¼에서 상대 ≤ 1e-3(결과를 본 뒤 결정; 처음 등록한 “커지지 않음” 조건은 실패) | 5.61e-4, 7.29e-4, 7.29e-4: 통과; 기울기는 일정한 차이에서 멈춤(아래) |
| V11b | refsol 대비 Re·Im n_g 오차가 × 1, ½, ¼에서 감소 | Re 5.24e-3, 2.81e-3, 1.50e-3; Im 2.69 %, 1.06 %, 0.40 %: 통과 |
| V11c | 단일 지점 n_g 대 추적 sweep, 상대 ≤ 1e-12 | 같음(상대 차 0): 통과 |

- **처음 등록한 V11은 실패했습니다.** 기준은 × 1에서 \|ΔRe n_g\| ≤ 1e-3, Im 2 % 이내였고, 기준값은
  physmat 분산을 넣어 1549 nm와 1551 nm에서 구한 refsol 중앙 차분 3.706654 − 2.688e-4i였습니다.
  이 기준은 기본 메시 자신의 n_eff 오차보다 작았습니다. V1은 그 오차를 × ¼에서만 판정합니다. 결과를
  본 뒤 V11a–c로 바꾸었습니다.

  | 메시 | Re n_eff 오차 | Re n_g 오차 | Im n_g 오차 |
  |---|---|---|---|
  | × 1 | 4.76e-3 | 5.24e-3 | 2.69 % |
  | × ½ | 2.18e-3 | 2.81e-3 | 1.06 % |
  | × ¼ | 0.87e-3 | 1.50e-3 | 0.40 % |

  추적 sweep도 같은 n_g를 줍니다. 오차는 거의 모두 n_eff의 것입니다.
- **dn_eff/dλ0의 정체 구간(V11a).** FEM 기울기는 refsol 값에서 상대 7.3e-4쯤 떨어진 채 멈춥니다.
  Re n_g로는 약 6e-4이며, 기본 메시의 5.2e-3과 비교되는 크기입니다. × ½에서 시험한 경우(기울기의 상대
  오차):

  | 경우 | 기울기 오차 |
  |---|---|
  | 배포 메시 방식, × ½(× ¼) | 7.29e-4(7.29e-4) |
  | PML 강도 3 대신 6 | 7.29e-4 |
  | PML 1 µm 대신 2 µm | 6.84e-4 |
  | 두 모형 모두 Si·SiO2 상수 굴절률 | 6.82e-4 |
  | 두 모형 모두 2 nm 간격 | 7.29e-4 |
  | 먼 영역 크기와 요소 크기를 한 번 더 반으로 | 1.18e-3 |
  | 세밀화 거리 2 µm | 1.15e-3 |

  차이는 PML 강도, 분산, 차분 간격, 코어 메시에 따라 바뀌지 않습니다. PML을 2 µm로 하면 −6 %
  움직입니다. 코어에서 먼 메시를 세밀하게 하면 n_eff는 refsol에 가까워지지만 차이는 1e-3을 넘게
  커집니다. **원인은 찾지 못했습니다.** 1e-3 기준은 배포 메시 방식에서 성립하며, 클래딩을 세밀하게 한
  메시에서는 성립하지 않습니다.
- **처음 등록한 V13**(slice P2, η ≥ 0.99, 블라인드)은 0.9903과 0.9875로 실패했습니다. 원인은 PML이
  아니라 기본 메시의 이산화 오차입니다.
  - 닫힌 설계 하나의 서로 다른 두 메시도 그만큼 다릅니다(× 1 대 × ½: 0.9933, 0.9920).
  - 공통 격자는 η를 최대 6e-4만 움직입니다(간격 15에서 3.75 nm).

  결과를 본 뒤 V13a–c로 바꾸었습니다.
- **한계.**
  - [이득 경계](pml_modes.md#이득-경계) 전에는 세밀한 열린 메시에서 무손실 TM-like 모드가
    빠졌습니다. 아주 작은 Im n_eff가 반대 부호로 나와 엔진이 `negative_imaginary_index`로
    거절했기 때문입니다(템플릿의 TM-like 모드, × ½와 × ¼). 이 경계로 그 모드가
    `negative_within_pml_bound` 표시와 함께 반환됩니다.
  - 굽힌 도파로와 스칼라 정식화는 이 값들을 얻지 않습니다.
  - 누설이 강한 모드의 유효 면적은 창에 따라 달라집니다.

### 광학 세션 파일(버전 9)

모든 실행이 실수 모드 두 개와 장을 가진 세션은 이전과 바이트 단위로 같은 버전 7로 씁니다. 버전 7이 담을 수
없는 실행(모드 1개 또는 3–8개, 복소 유효 굴절률, 장이 없는 실행, 모드 3 이상을 보이는 보기)이 생기거나 입력이
[버전 8](#입력-파일의-study-설정버전-8)이면 버전 9로
씁니다. 버전 6·7 파일을 열어도 다시 쓰지 않습니다. 그 실행은 모드 두 개로 읽고, TE 비율과 유효 면적은
Studio가 저장 샘플에서 계산하며, 세션은 다시 버전 7로 써집니다. 버전 9 이전 Studio는 버전 9 파일을 *This
session file is version 9, newer than this Studio reads (versions 6–8). Open it in a newer Studio.*로
거부합니다. 다중물리 세션은 버전 8 그대로입니다. 브라우저 복구도 같은 텍스트를 보존하므로 같은 규칙을 따릅니다.

버전 9 파일은 정확히 다음 키를 가진 JSON 객체 하나입니다: `format`(`"openphysics-studio-session"`),
`version`(9), `application`(`"optical"`), `input`(버전 7 입력 파일), `runs`(최대 여섯 개), `selected`(실행의
`job` 또는 null), `comparison`(`job` 두 개 또는 null), `view`(모두 필수. 버전 7과 같되 `mode`는 0–7이며 선택한 실행의
모드 수보다 작음). `input`은 버전 8 입력 파일(study 설정)일 수도 있습니다. 입력이 버전 8인 세션은 모든 실행이
버전 7에 맞아도 버전 9로 쓰며, 그런 입력을 담은 버전 6·7 세션은 거부합니다(*A version 7 session holds an
input file of version 6 or 7.*, 버전 6도 마찬가지). 그래서 버전 6·7 파일에서 읽은 실행의 굴절률이 n = 1.45 위에서
순서대로가 아니면 Modes to find가 2가 아니거나 군굴절률 선택이 켜진 동안 저장할 수 없습니다. 거부는 그 실행을
밝히고 설정이 버전 9를 요구한다고 말합니다. 브라우저 복구는 계속됩니다. 그 노트북을 설정 없이 버전 7로
보존하고, 메시지 줄과 복구 세부 정보에 한 번 그렇게 알립니다(*Browser recovery kept this notebook without
Modes to find 3: …*). 입력 파일을 버전 7까지 읽는 Studio는 그런 버전 9 파일을 *Unsupported project format or
version.*으로 거부합니다. 실행마다 다음 키를 이 순서로 가지며, 다른 키는 이름을 밝혀 거부합니다.

| 키 | 형식 | |
| --- | --- | --- |
| `job`, `completedAt`, `label`, `pinned`, `origin`, `serverVersion`, `input` | 버전 7과 같음 | 필수 |
| `settings` | 버전 7과 같되 `adapter: "optical-shapes-v8"`, `mode_count` 1–8 | 필수 |
| `effective_index` | 수 k개 또는 `{"re": [k], "im": [k]}`. 1 ≤ k ≤ `mode_count`, Re n_eff 순서, 모든 Re가 1.45보다 큼 | 필수 |
| `field` | 모드 k개의 `{node_coordinates, triangles, real, imag}`(버전 7처럼 이 네 키만 읽음. `field` 안의 다른 키는 거부하지 않으며 digest가 덮고 다시 쓰지 않음) | 선택 |
| `te_polarization_fraction` | [0, 1]의 수 또는 null k개: 엔진의 값(`field` 없이 쓴 실행은 그 실행이 보이던 값) | 선택, `field`가 없으면 필수 |
| `effective_area` | 0보다 큰 m² 단위 수 또는 null k개: 엔진의 값(`field` 없이 쓴 실행은 그 실행이 보이던 값) | 선택, `field`가 없으면 필수 |
| `group_index`, `group_index_method` | 수 또는 null k개(null: 엔진이 대응시키지 못한 모드); 1–64자 텍스트(`group_index`와 함께만), `central_difference <간격> <추적기>` 형식, 예: `central_difference 1 nm electric-l2-assignment-v1` | 선택: Also compute group index로 실행한 경우 |
| `digest` | `"sha256:<hex>"` | 필수 |

digest는 digest를 뺀 실행을 키 정렬 JSON(버전 8의 수 규칙, 음의 0은 `-0.0`)으로 쓴 텍스트의 SHA-256이므로
실행의 다른 모든 키를 덮습니다. 바뀐 실행은 *Run 1 changed after it was saved (its check value does not
match).*로 거부하며, 모드 수가 8을 넘으면 *Run 1 asks for 9 modes; this Studio reads 1 to 8.*로 거부합니다.
Studio는 스스로 거부할 파일을 쓰지 않습니다. 버전 6·7 파일에서 읽은 실행의 굴절률이 n = 1.45 위에서 순서대로가 아니면 버전 7 세션에는 남을 수 있지만, 버전 9가 필요한 저장은 그 실행을 밝혀 거부합니다. 수는 버전 8처럼 쓰며, Studio가 읽은 실행(그때 origin은 `imported`)으로 쓴 파일은 다시 써도 바이트 단위로
같습니다. digest는 손상되거나 손으로 고친 파일을 찾아낼 뿐 인증이 아닙니다.

템플릿 메시(삼각형 2275개)에서 모드 8개인 실행 여섯 개는 약 9.4 MB, 모드당 약 0.2 MB입니다. 열린 실행은 물리 창만
보존합니다: T16 실행은 3.9 MB(PML 포함 13.4 MB), 모드 3개와 군굴절률을 더한 T16은 5.6 MB(19.0 MB)입니다. 측정은
`tools/studio_open_field_size.mjs`입니다. 2026-11-24에 T18(실리콘 기판 위 스트립, 코어 메시 30 nm)로 잰 크기: 모드 2개 닫힌
실행 2.10 MB, 모드 4개 3.78 MB, 모드 4개 closed near 2.46 3.75 MB, 모드 2개 열린 실행은 n_g와 상관없이 3.94 MB(장이 각각의
99 %, 장 없는 실행은 3–21 kB)여서, T22의 여섯 번째 실행이 세션을 22 MB로 만들었습니다. [단정밀도](#압축-필드단정밀도)로는 같은
장이 1.02, 1.74, 1.74, 1.11 MB입니다. [실행 보관](#실행-보관-값과-필드)부터
광학 모델은 장을 하나의 예산 안에서 보관하므로 세션이 한도를 넘지 않고, Save는 묻지 않으며, 브라우저 복구는 Save와 같은
텍스트를 씁니다. 아래의 질문, 거부, 복구 규칙은 탭이 파일보다 많이 담는 두 경우(그 절에서 설명)에만 남습니다.

한도를 넘는 세션은 다중물리 세션처럼 먼저 묻습니다. *Keep fields for selected and pinned runs*는 나머지
실행을 `field` 없이 n_eff·TE 비율·유효 면적과 함께 쓰고, Cancel은 아무것도 쓰지 않으며, 선택·고정 실행만으로도
한도를 넘으면 선택 실행과 고정 실행을 따로 밝혀 저장을 거부합니다: *The selected run (Run 6) and the pinned runs
(Run 4, Run 5) are 46.2 MB with their fields, over the 16.8 MB session limit. Unpin some of them.*(고정 실행이 하나면
*Unpin it.*). 그중 고정 실행이 없으면 *The selected run (Run 6) is 18.9 MB with its fields, over the 16.8 MB session
limit. Select a different run before saving, so this one is saved without its fields, or run it again with fewer
modes.*라고 합니다. 복구 오류도 *Recovery snapshot exceeds 16 MiB:* 뒤에 같은 말을 합니다. 결과로 세션이 한도를 넘으면 결과
메시지에 *Session is now 18.9 MB, over the 16.8 MB limit, and File › Save will refuse:*와 거부 문구, *Browser recovery is off.*가
붙고, 필드가 들어오지 않았는데 텍스트가 한도를 넘게 커졌을 때는 다음 결과의 줄이 *Session is now 17.0 MB, over the 16.8 MB limit.
Browser recovery keeps every run's values; the field plots of Run 6 are not kept. File › Save will ask whether to keep the field
plots of the selected and pinned runs only (Runs 1, 2 and 9).*입니다. round 24(B3)는 이 줄들의 단위를 MB 소수 한 자리 하나로
맞췄습니다(16.8 MB를 조금 넘는 크기는 소수 두 자리). 전체 텍스트가 한도를 넘으면 브라우저 복구는 묻지 않고 선택·고정 실행의 장을
보존하고, 그다음(round 23) 나머지 실행의 장을 새것부터 기록이 16 MiB 안에 머무는 동안 더하며, 헤더가 뺀 실행을 밝힙니다: *… ·
kept for recovery in this browser without the fields of Run 1 and Run 2*. 장을 뺀 기록을 복원하면 메시지에 *Fields not kept for
Run 1 and Run 2; their n_eff, TE fractions and effective areas were.*가 붙습니다.

### 광학 세션 파일(버전 12)

세션 버전 12(설계 *Stable run numbers and the project name after recovery*)부터 광학 실행은 파일과 브라우저
복구에서도 번호를 유지합니다. 버전 12는 버전 10의 열린 경계와 버전 11의 닫힌 창 탐색을 담은
[버전 9](#광학-세션-파일버전-9)에 실행마다 키 하나를 더한 것입니다: `number`, 탭 안의 실행 번호로 `job` 바로
다음에 오고 실행의 `digest` 안에 들어갑니다. 최상위 키는 버전 9와 같습니다. 버전 12는 버전 9~11이 담는 모든 실행을
담습니다.

- **언제 쓰는가.** 어떤 실행의 번호가 목록 안 자리와 다를 때만 씁니다. 예를 들어 한도가 Run 1을 내보낸 뒤나
  파일에서 실행을 추가한 뒤에는 Run 2~7을 버전 12로 씁니다. 목록 순서대로 1, 2, 3 … 으로 번호가 매겨진 세션은
  전처럼 버전 11, 10, 9, 7로 바이트 그대로 씁니다. File › Save(세션 파일 또는 프로젝트 파일의 광학 항목)와 브라우저
  복구는 같은 텍스트를 씁니다.
- **읽기.** File › Open, Open project, Restore는 저장된 번호를 유지하므로 실행 목록, 내보내기 줄과 그
  **Pin Run N** 버튼, Compare 선택 상자, *No need to run: Run N*, 복구 목록이 전과 같은 실행을 가리킵니다. 버전
  6, 7, 9~11 파일은 전처럼 파일 순서대로 1부터 번호를 매깁니다. 저장된 카운터는 없습니다: 다음 실행은 가장 큰
  번호 + 1을 받고(가장 큰 번호가 8인 파일 뒤의 다음 실행은 Run 9), 가장 큰 번호의 실행은 결코 내보내지 않습니다
  (한도는 새 실행을 남기고, **Keep Run N, drop … instead**와 Add runs from file은 다른 실행만 내보냄). 작업이
  다시 돌아온 실행은 번호와 자리를 유지합니다.
- **검사.** 실행을 읽기 전에 각 `number`는 있어야 하고(*Run 3: missing number.*, 자리로 밝힘), 안전한 정수
  범위 안의 1 이상 정수이며(*Run 3: invalid run number.*), 한 번만 쓰이고(*Two runs have the same number 7.*),
  목록 순서대로 엄격히 커져야 합니다(*Run 3 is numbered 5, not after Run 2's 7.*). 다른 상한은 없습니다. 저장 뒤
  고친 번호는 실행의 digest에 걸립니다(*Run 2 changed after it was saved (its check value does not match).*).
  그다음 실행 자체의 검사는 저장된 번호로 실행을 밝힙니다(*Run 6: invalid search target. …*). 버전 9~11은 여전히
  `number` 키를 거부합니다(*Run 1: unknown key "number".*).
- **이전 Studio.** 버전 11까지 읽는 Studio(main fc654fe)는 버전 12 파일을 이름을 밝혀 거부합니다: *This session
  file is version 12, newer than this Studio reads (versions 6–11). Open it in a newer Studio.*, 프로젝트 파일
  항목이면 앞에 *Optical waveguide: *가 붙습니다. 그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않으므로(기록을
  넘겨받기 전에 읽음) 그 기록을 덮어쓰지 않습니다. 프로젝트 파일은 버전 1 그대로이고, 광학 문서·어댑터·요청·결과,
  다중물리 세션(버전 8), 실행 표 CSV도 바뀌지 않습니다.
- **번호 문장 없음.** 버전 12 이전에 쓴 세션은 실행 번호를 담지 않으며, 그 실행은 파일 안 자리로 번호가 매겨집니다.
  Studio는 그 번호가 정확할 때만 이전 버전을 씁니다. 그래서 열기나 복원의 어떤 메시지도 번호에 대해 말하지 않습니다
  (round 19의 *Runs are numbered from 1 in this tab; names and pins are kept.*는 없어짐).
- **Add runs from file**은 추가한 실행을 파일 순서대로 탭의 가장 큰 번호 다음부터 번호를 매기고, 번호가 바뀌면
  그렇게 밝힙니다: *Added Run 2 and Run 4 of design-b.json as Run 9 and Run 10.* 이미 탭에 있는 작업은 탭의 번호를
  유지합니다.

검사는 `tests/simcase/studio_session_numbers.cjs`(K1: 이전 광학 fixture, 다중물리 fixture, 프로젝트 fixture를
모두 읽고 다시 써서 바이트 그대로; K2: 실행 3, 5, 6, 7, 8, 9의 버전 12 fixture `optical-v12-numbers.json`과 그
거부; K3·K9: main fc654fe가 읽는 결과 `refusals-v12-fc654fe.json`), `tests/simcase/studio_session_numbers_page.cjs`
(K6: 결과·고정·교환·가져오기·저장·열기·복원 2400 단계의 시드 고정 무작위 순서; K7: 헤더 줄; K10: 버전 7, 11, 12 파일에 번호 문장 없음),
`tools/studio_browser/studio_project_browser.mjs`의 K4/K5 단계입니다.

### 실행 보관: 값과 필드

실행 보관(설계 *Keeping more runs*, round 24 B1)부터 광학 모델은 실행 최대 20개의 **값**을 보관하고, 그 **필드**는 하나의
예산 안에서 보관합니다. 예산은 탭, File › Save, 프로젝트 파일의 광학 항목, 브라우저 복구가 함께 쓰므로 탭이 보여 주는 것이
파일이나 복원이 되돌려 주는 것입니다. 전에는 실행 여섯 개를 통째로 보관했습니다: 일곱 번째 실행은 실행 하나를 값까지 내보냈고,
16 MiB를 넘는 탭은 Save가 묻고 복구가 빠뜨리는 필드를 보여 주었습니다.

- **값.** 실행의 값은 n_eff(실수부와 허수부), TE 비율, 유효 면적, n_g, 열린 실행의 후보입니다. 모든 실행이 값을 보관합니다.
  필드 없는 실행은 파일에서 3–21 kB이고, 그런 실행 20개는 0.5 MB보다 작습니다.
- **예산.** 16 MiB 세션에서 입력용으로 남겨 두는 16 KiB를 뺀 16,760,832바이트이며, 16.8 MB로 말합니다. 세션 텍스트에는 결과
  사이에 바뀌는 입력, 비교, 보기도 들어 있으므로, 16 KiB는 예산까지 찬 탭이 그런 편집 뒤에도 16 MiB 안에 머물게 합니다.
- **필드가 빠지는 때.** 필드가 들어올 때만입니다: 새 결과, 다시 계산한 필드, Add runs from file, File › Open이나 Restore,
  그리고 **Keep Run N, drop … instead**가 실행을 되돌릴 때. 실행을 선택하거나, 고정하거나, 고정을 풀거나, 이름을 붙이거나,
  비교해도 필드는 빠지지 않습니다. 그래서 탭은 지금 아래 순서가 고를 것보다 많은 필드를 담을 수 있지만, 예산보다 많이 담지는
  않습니다.
- **순서.** 필드가 들어오면 선택된 실행, 그다음 방금 필드가 들어온 실행(다시 계산했거나 되돌린 실행이 선택된 실행이 아닐 때),
  그다음 고정된 실행을 새것부터, 그다음 나머지 실행을 새것부터(실행 번호가 큰 것부터) 보관합니다. 각 필드는 세션이 예산 안에
  머무는 동안 더하고, 들어가지 않는 필드는 건너뛰고 그다음 오래된 것을 시도합니다. 고정은 실행의 값을 20개 한도의 내보내기에서
  지키고 그 필드를 고정되지 않은 실행보다 앞에 두지만, 필드를 보장하지는 않습니다.
- **문구.** 실행 전, 같은 형상·경계·Modes to find의 가장 새 실행이 새 필드의 크기를 알려 줄 때 **Run study** 옆 줄이 값만
  남을 실행을 밝힙니다: *If you run: Run 3 (closed · 4 modes · 700 × 300 nm) keeps its values, not its fields*와 **Pin Run 3**
  (둘 이상이면 *… and Run 5 (…) keep their values, not their fields*). 그런 실행이 없으면, 16.8 MB에 남은 공간이 지금 유지된
  가장 작은 필드보다 작을 때만 *If you run: older runs' fields may not be kept (16.8 MB limit) · pin a run to keep its fields first*
  (round 25, A1. 실행을 밝히지 않으므로 Pin 버튼 없음)를 보이고, 그 밖에는 아무 말도 하지 않습니다. 두 줄 모두 결과가 도착할 때
  적용할 크기로 셉니다: 필드가 아직 텍스트인 탭에서 필드를 모두 텍스트로 담을 수 없게 되는 결과는 먼저 모든 필드를 압축하므로
  ([압축 필드](#압축-필드단정밀도)), 줄은 단정밀도로도 남지 못할 실행만 밝힙니다(round 26, C1). 실행이
  계산하는 동안: *When this run finishes, Run 3 (…) keeps its values, not its fields*. 실행이 20개이면 위의 내보내기 문구가
  그대로입니다. 결과 뒤에는 Messages가 *Run 3 (…) keeps its values; its fields were not kept (16.8 MB limit).*와
  **Recompute Run 3's fields**를, 고정되지 않고 선택되지 않은 다른 실행의 필드가 그만큼 크면 **Keep Run 3's fields, not Run 4's
  (…)**를 둡니다. 그 버튼은 *Run 3's fields are back; Run 4 (…) keeps its values, not its fields.*로 답합니다. 고정된 실행의
  필드가 빠지면: *Run 2 (pinned) keeps its values; its fields were not kept: the selected and pinned runs' fields are 17.4 MB,
  over the 16.8 MB limit. Unpin a run to keep the newer fields first.* 실행 목록은 그런 실행에 *· values only*를 붙이고, 트리는
  *Runs · 9 of 20*, 실행 목록 아래 안내는 *Up to 20 runs are kept with their values. Fields are kept up to 16.8 MB. When a result
  or a recompute arrives, Studio keeps the selected run's fields first, then pinned runs', then the newest. Selecting a run does not
  bring its fields back; Recompute does. Pinned runs stay; when a 21st run arrives, the oldest unpinned run is replaced. …*입니다
  (round 25, A1: 필드는 필드가 도착할 때만 옮겨 갑니다). 복구가 탭을 그대로 담으므로 헤더는 *… kept for recovery in this browser*입니다.
- **필드 없는 실행.** Results는 모드 표, 후보, 입력 줄을 보이고, 필드 보기 자리에 *Run 4's fields are not kept; its n_eff, TE
  fractions and effective areas are kept. Fields are kept up to 16.8 MB. When a result or a recompute arrives, Studio keeps the
  selected run's fields first, then pinned runs', then the newest. Selecting a run does not bring its fields back; Recompute does.*
  (필드 없이 파일에서 읽은 실행은 *Run 4's fields were not kept in the session file. …*)와 **Recompute Run 4's fields**,
  이 탭에서 계산한 실행이면 *· about 2 min*(그 실행의 경과 시간. 열거나 복원한 실행에는 없음)을 둡니다. 필드 PNG 내보내기는
  *Recompute Run 4's fields first*라는 제목으로 기다리고, 실행 표 CSV는 동작합니다. Compare는 다른 입력과 모드를 번호 순으로 나열한
  값 표(*Modes of A and B listed by mode number, not matched by overlap*), *Run 4's fields are not kept, so its modes are listed by
  number and not plotted.*와 버튼을 보이며, 두 실행 모두 필드가 있으면 그림과 겹침에 따른 Δn_eff가 돌아옵니다. 그런 실행의
  *No need to run*은 *No need to run: Run 4 already has these values; its fields are not kept. Run study adds a copy with the
  same values.*이고, **Show Run 4**와 **Recompute Run 4's fields**가 있습니다.
- **Recompute Run N's fields**는 실행이 계산될 때의 문서를, **Use this run's inputs**가 설정하는 대로(Modes to find, 단계를 포함한
  군굴절률, 바깥 경계, Search near n_eff) 저장된 입력과 설정으로 다시 만들어 같은 검증·실행 요청으로 보냅니다. 새 실행이 아닙니다:
  번호를 쓰지 않고 목록에 들어가지 않으며, 현재 입력, Undo, 선택된 실행은 그대로입니다. 작업 패널은 *Recomputing Run 4's fields ·
  about 2 min*이고, **Stop waiting**은 실행과 같이 동작합니다. 실행이 저장한 모든 값을 다시 계산한 결과와 각각 상대 1e-12(1e-3보다
  작은 값은 절대 1e-15)로 비교합니다. 일치하면 필드를 job, 번호, 이름, 고정, 시각, 출처가 그대로인 같은 실행에 붙이고(*Run 4's
  fields recomputed from its stored inputs; its values match.*), 필드가 들어왔으므로 위 순서를 적용합니다. 그렇지 않으면 아무것도
  바꾸지 않습니다: *Run 4's fields were not recomputed: mode 1 n_eff came out 2.439316630, stored 2.439316632. Run 4 is unchanged.
  Use this run's inputs and Run study to make a new run.*(버전이 다르면 값 뒤에 *(stored by Studio 0.9.3; this is 0.9.4)*).
  서버가 이제 거부하는 문서는 *Run 4's fields cannot be recomputed:*와 서버의 말을 보입니다. 다시 계산은 같은 빌드와 같은 스레드
  설정에서 일치합니다: 그때 풀이는 비트 단위로 재현됩니다(측정: 단일 스레드, 그리고 기본 스레드끼리). 다른 스레드 수로 계산한
  실행은 일치하지 않을 수 있으며(열린 실행은 스레드 하나와 기본 스레드 사이에 최대 5e-11 달랐음), 그러면 Studio는 실행을 바꾸지
  않습니다.
- **탭이 파일보다 많이 담는 경우.** 두 경우이며, Save와 복구는 각각 [버전 9](#광학-세션-파일버전-9)의 질문, 거부, 복구 규칙으로
  알립니다: 선택된 실행 하나만으로 예산을 넘을 때(모드 8개 열린 실행이 가까이 갈 수 있음) 탭은 그 실행이 선택된 동안 필드를
  보관합니다. 그리고 마지막으로 필드가 들어온 뒤 세션이 입력용 16 KiB보다 더 커졌을 때입니다. 입력에는 한도가 있으므로(광학 형상
  8개, Joule 형상 8개, 재료 6개) 두 번째 경우는 드물며, 다음에 필드가 들어오면 예산 안에서 다시 고릅니다.
- **측정**(2026-11-25, `tools/studio_run_retention.mjs`): T18 혼합 결과 20개(닫힌 모드 2개, 닫힌 모드 4개, closed near 2.46,
  n_g가 있는 열린 실행; Run 2 고정)는 텍스트로 필드 4개를 보관합니다. 세션은 결과마다 최대 16.6 MB이고, 필드 없는 기록 20개는
  0.15 MB입니다. [압축 필드](#압축-필드단정밀도)로는 같은 결과 20개가 필드 11개(Run 2와 11~20)를 보관합니다.

검사는 `tests/simcase/studio_run_retention_fields.cjs`(순서, 문구, 번호에 대한 2000단계의 시드 고정 순서열, 파일·복구와 탭의
비교, 위 두 경우), `tests/simcase/studio_run_retention_recompute.cjs`, 도구의 `k1`과 `k5` 명령,
`tools/studio_browser/studio_workspace_browser.mjs`의 RT 단계(실행 보관)입니다.

### 압축 필드(단정밀도)

설계 *Compact field encoding*(라운드 25 A1)부터 필드를 단정밀도로 보관할 수 있어, [16.8 MB 예산](#실행-보관-값과-필드)에 더 많은
필드가 들어갑니다.

- **필요할 때만.** 탭의 모든 필드가 텍스트로 들어가는 동안에는 아무것도 바뀌지 않으며 파일도 전처럼 씁니다. 필드를 모두 텍스트로
  담을 수 없게 되는 첫 도착(결과, 재계산한 필드, Add runs from file, 또는 실행을 되돌리는 **Keep Run N, drop … instead**) 때 탭의
  모든 필드를 단정밀도로 보관하고, 줄어든 크기로 실행 보관의 순서를 적용합니다. Messages는 이를 알리지 않습니다(round
  27, D1. 25·26차에는 문장이 있었음). 실행 목록 아래 안내와 압축 실행의 장 보기 아래 줄이 해당하는 곳에서 알립니다. 그때부터
  저장한 파일은 광학 세션 버전 14이며, 이전 Studio는 이름을 들어 거부합니다. 그 뒤 들어오는 필드도 모두 같은 방식으로 보관하며, 탭은
  되돌아가지 않습니다. File › Open과 Restore는 필드를 모두 텍스트로 담을 수 있는 한 파일에 담긴 그대로 보관하므로, 열어서 바꾸지
  않고 다시 저장한 파일은 원래 바이트와 같습니다.
- **바뀌는 것.** 장 표본을 float32로 반올림합니다(유효숫자 약 7자리, 상대 오차 최대 2^-24, 약 6e-8). 노드 좌표와 삼각형은 그대로
  보관하므로 창, 잘라내기, 물리 창은 바뀌지 않습니다. n_eff, TE 비율, 유효 면적, n_g, 열린 실행의 후보는 실행이 전에 보여 준 값을
  실행과 함께 저장합니다. 장 보기, 탐침, 단면, Compare, PNG 내보내기는 float32 표본을 읽으므로, 복구하거나 연 파일은 탭이 보여 준
  것과 똑같이 보여 줍니다. T18 결과로 측정하면, 압축 필드에서 계산한 TE 비율과 면적은 최대 상대 7e-9, 정규화한 장 보기는 6e-8
  차이가 나며, 탐침의 6자리 표시는 삼각형의 약 1 %에서 마지막 자리가 1 다릅니다.
- **문구.** 압축 실행의 장 보기 아래 Results: *Field at single precision (float32). The values above are the engine's.* Export this
  run: *… with the run's inputs and fields (fields at single precision) …*(버전 14 파일). 탭에 압축 필드가 생기면 실행 목록 아래
  안내에 *When fields would not all fit, they are kept at single precision.*이 붙습니다. 단면 CSV의 머리글과 열은 그대로이며,
  relative_amplitude [1]은 정규화한 float32 표본입니다.
- **단정밀도로 담을 수 없는 필드**(±3.4e38를 넘는 표본, 또는 0이 되거나 1.2e-38 아래 비정규 수가 될 0이 아닌 표본)는 텍스트로
  남습니다. 엔진 장은 최대 1로 정규화되므로 합성하거나 고친 파일만 그런 필드를 담습니다.
- **전체 정밀도.** 탭이 압축되면 float64 필드는 남지 않습니다. **Recompute Run N's fields**는 내보낸 필드를 되찾고 모든 값을
  1e-12까지 검사한 뒤 다른 필드처럼 단정밀도로 보관합니다. float64 표본이 필요하면 **Use this run's inputs** 다음 Export solver
  JSON으로 문서를 내보내 simcase로 실행하십시오.
- **한계.** 버전 6이나 7 파일에서 처음 연 실행의 저장된 TE 비율과 유효 면적은 Studio가 그 파일의 장에서 계산한 값입니다. 저장한
  뒤에는 Studio가 이를 저장된 값으로 표시합니다. TE 비율이나 유효 면적이 수가 아닌 실행(프로젝트 고정 파일 `project-v1.json`의
  실행처럼 합성 파일에만 있음)이 있으면 압축 필드 전과 같이 탭에 필드 예산이 없고, 그 필드는 그대로 남습니다.
- **크기**(2026-11-25, 실리콘 기판 위 T18 스트립, 코어 메시 30 nm; 텍스트 → 단정밀도): 닫힌 모드 2개 2.25 → 1.02 MB, 닫힌 모드
  4개 4.10 → 1.74 MB, closed near 2.46 모드 4개 4.08 → 1.74 MB, 열린 모드 2개(n_g 유무와 관계없음) 3.92 → 1.11 MB(노드 6,263개,
  삼각형 12,253개). 압축 필드의 크기는 개수에서 정해집니다: 32·k·T + 4⌈16N/3⌉ + 4⌈12T/3⌉ 문자와 키(모드 k개, 노드 N개, 삼각형
  T개). T18 필드 여섯 개(텍스트 16.6 MB)인 탭의 변환은 Node에서 112 ms, 필드 11개(텍스트 13.6 MB)인 탭은 Chrome에서 68 ms였습니다. 브라우저에서
  닫힌 T18 실행 셋의 장 보기, 단면, 장 PNG는 변환 전후에 같았고, 31개 보기 중 하나에서 4픽셀이 색 1단계 달랐을 뿐입니다. Deflate는 측정했으나 쓰지 않습니다: 열린 필드에서
  1.05배, 닫힌 필드의 허수부에서 최대 2.8배(닫힌 필드 표본의 절반이 정확히 0).

검사는 `tests/simcase/studio_field_encoding_format.cjs`(형식, F1, F3, F4, F10), `tests/simcase/studio_field_encoding_tab.cjs`(F2:
필드가 들어가는 동안 변환 없음, main 499a0d3과 같은 텍스트; F11: 변환이 있는 2000단계의 시드 고정 순서열; F6과 F8: 압축 필드에서
Studio가 계산하는 것), `tests/simcase/test_studio_field_encoding.py`(F5: NumPy와 같은 문자열), `tools/studio_field_encoding.mjs`
(`f9`, `f14`, `f16`, `sizes`)입니다.

### 압축 맵(단정밀도)

설계 *Session versions 16 and 17*(S3)부터 가열 실행의 맵을 [압축 필드](#압축-필드단정밀도)처럼 압축해 보관할 수 있어,
[가열 모델의 실행 보관](#다중물리-모델의-세션-파일버전-15) 16.8 MB 예산에 맵이 더 많이 들어갑니다.

- **필요할 때만.** 탭의 모든 맵이 텍스트로 들어가는 동안은 아무것도 바뀌지 않습니다: 파일은 버전 8이나 15로 바이트
  그대로입니다. 맵을 모두 텍스트로 담을 수 없게 되는 첫 도착(결과, 재계산, Open, Restore, 맵을 되돌리는 **Keep Run N's
  maps**)에서 탭의 모든 맵을 그 자리에서 압축하고, 더 작은 크기로 실행 보관 순서를 적용합니다. 그 뒤 도착하는 맵은 모두
  압축하며 탭은 되돌아가지 않습니다. Open과 Restore는 맵을 모두 텍스트로 담을 수 없을 때가 아니면 파일이 담은 그대로 맵을
  둡니다. Messages는 이를 말하지 않고, 그 뒤 파일은 [버전 17](#다중물리-모델의-세션-파일버전-17)입니다.
- **바뀌는 것.** 노드 온도와 굴절률 맵은 float64 기준값에서의 float32 오프셋으로 되읽혀 열 범위나 영역 안 퍼짐의 2⁻²⁴
  이내입니다(측정: 1 µK와 7.3·10⁻¹² 미만). 그리는 결합 온도는 삼각형마다 해독한 노드 온도 3개의 평균입니다. n_eff, 열
  범위(*Minimum T*, *Maximum T*), 결합 검사, 반복 기록은 서버의 값 그대로입니다. 잰 모델 넷에서 맵의 범례와 접근 가능한
  이름은 같고, 열·n·Δn 맵의 색은 바뀌지 않으며, 0.03 K에만 걸치는 코어 온도 맵에서는 코어 삼각형의 0.27~2.3 %가 255단계 중
  한 단계 바뀝니다.
- **문구.** 맵이 압축된 실행의 맵 아래: *Maps at single precision (float32). The values above are the engine's.* 탭이 압축
  맵을 가지면 실행 목록 아래 안내에 *When maps would not all fit, they are kept at single precision.*가 붙습니다. *If you run:
  …*은 다음 도착이 쓸 압축 크기로 셉니다.
- **텍스트로 남는 맵:** 영역 이름이 256개보다 많거나, 오프셋 뒤 값이 float32를 넘거나, 결합 맵에 결합 원천의 노드 온도가 없을 때.
- **측정**(2026-11-26, `node tools/studio_heated_retention.mjs hq6`, 모델마다 결과 20개): 실행당 압축 맵은 템플릿 0.14 MB(텍스트
  0.37 MB), 0.12 µm 0.56 MB(1.49 MB), 0.08 µm 1.03 MB(2.79 MB), 슬래브 0.95 MB(2.53 MB)이고, 예산은 템플릿 20개(변환 없음),
  0.12 µm 20개(결과 12에서 변환), 0.08 µm 15개(6에서), 슬래브 17개(7에서)를 보관합니다. 더 촘촘한 메시에서 20개 모두를 담으려면
  실행들이 저장된 메시 하나를 함께 써야 하며(좌표와 삼각형이 압축 실행의 3분의 2), 이 설계에 들어 있지 않습니다.

검사는 `tests/simcase/studio_heated_compact_tab.cjs`(탭 규칙, 텍스트로 남는 맵, 어림, 문구, 시드 고정 600단계 순서열)와
엔진 결과에서 `tests/simcase/studio_heated_retention_engine.cjs`(HQ5 Results 페이지, HQ6 개수; `tools/studio_heated_retention.mjs`의
`hq5`와 `hq6`)에 있습니다.

### 광학 세션 파일(버전 13)

버전 13은 실행을 최대 20개 담는 [버전 12](#광학-세션-파일버전-12)입니다: 실행 기록(`job` 다음의 `number`, 같은 키, 같은
digest)과 최상위 키가 같습니다. 버전 6~12는 실행을 최대 여섯 개 담습니다.

- **언제 쓰는가.** 세션의 실행이 여섯 개보다 많을 때만 씁니다. 실행이 여섯 개 이하인 세션은 전처럼 버전 12, 11, 10, 9, 7로
  바이트 그대로 쓰므로 이전 Studio도 그대로 읽습니다. 실행이 여섯 개 이하인 버전 13 파일(손으로 고친 것)도 읽습니다.
- **읽기.** File › Open, Open project, Restore, Add runs from file은 실행을 최대 20개 읽습니다. 실행 21개인 파일이나 실행 일곱
  개인 버전 12 파일은 *Unsupported session format or run count.*로 거부합니다. 번호 검사는 버전 12와 같습니다.
- **이전 Studio.** 버전 12까지 읽는 Studio(main 3f16709)는 실행 수를 세기 전에 버전 13 파일을 이름을 들어 거부합니다: *This
  session file is version 13, newer than this Studio reads (versions 6–12). Open it in a newer Studio.*(프로젝트 파일의 항목은 앞에
  *Optical waveguide: *). 그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않습니다. 그런 Studio와 실행을 나누려면 최대 여섯 개를
  내보내십시오(Export this run, 또는 실행 여섯 개의 세션). 프로젝트 파일은 버전 1 그대로이고, 광학 문서, 어댑터, 결과,
  다중물리 세션(버전 8), 실행 표 CSV도 그대로입니다.

검사는 `tests/simcase/studio_run_retention_format.cjs`입니다(K2: 이전 고정 파일을 모두 바이트 그대로 다시 씀; K3: 실행 2와
4~11의 고정 파일 `optical-v13-nine-runs.json`; K4: main 3f16709가 읽는 것, `refusals-v13-3f16709.json`).

### 광학 세션 파일(버전 14)

버전 14는 실행이 압축 필드([압축 필드](#압축-필드단정밀도))를 담을 수 있는 [버전 13](#광학-세션-파일버전-13)입니다: 최상위 키, 실행
0~20개, 버전 13의 실행 기록과 digest가 같습니다. 필드는 버전 13의 중첩 숫자이거나, 다음 키를 이 순서로만 갖는 압축 필드입니다:

```json
"field": {
  "encoding": "f32-base64-v1",
  "counts": {"modes": 2, "nodes": 6263, "triangles": 12253},
  "node_coordinates": "<base64: nodes × 2 float64, little-endian, metres>",
  "triangles": "<base64: triangles × 3 uint32, little-endian>",
  "real": "<base64: modes × triangles × 3 float32, little-endian>",
  "imag": "<base64: the same for the imaginary parts>"
}
```

- **배치.** 각 배열은 지금의 중첩을 펼친 것입니다: 모드, 삼각형, x·y·z; 노드, x·y; 삼각형, 세 인덱스. Base64는 RFC 4648의 표준
  알파벳에 패딩을 붙이고 줄바꿈은 없습니다. NumPy의 `astype('<f4')`, `'<f8'`, `'<u4'`와 표준 라이브러리 base64는 같은 문자열을
  씁니다.
- **저장된 값.** 압축 필드를 가진 실행은 TE 비율과 유효 면적도 저장합니다.
- **언제 쓰는가.** 압축 필드를 가진 채 보관된 실행이 있을 때만 씁니다. 그 밖에는 버전 13, 12, 11, 10, 9, 7로 바이트 그대로
  씁니다. 압축 필드가 없는 버전 14 파일도 읽습니다. 압축 필드는 읽은 문자열 그대로 다시 쓰므로, 읽고 다시 쓴 버전 14 파일은 원래
  바이트와 같습니다.
- **거부**(각각 실행을 밝힘): *Run 5's field is encoded as "…", which this Studio does not read.*; *Run 5's compact field must
  hold encoding, counts, node_coordinates, triangles, real, imag in this order, and nothing else.*; *Run 5's compact field counts
  must be whole numbers: modes 1 to 8, nodes 3 to 250000, triangles 1 to 500000.*; *Run 5's compact field holds 1 modes; the run
  has 2.*; *Run 5's compact field real is not canonical base64.*; *Run 5's compact field triangles holds 36 bytes; its counts give
  24.*; *Run 5's compact field imag holds a value that is not a finite number.*; *Run 5's compact field triangle 2 names node 5,
  outside 0–4.*; *Run 5's compact field triangle 1 repeats a node.*; *Run 5 has a compact field and no saved TE fractions and
  effective areas.*; 버전 13 이하 파일에서는 *Run 3: a compact field is read from a version 14 session file only.* 해독한 필드는
  그 뒤 중첩 숫자 필드의 모든 검사를 거칩니다.
- **이전 Studio.** 버전 13까지 읽는 Studio(main 499a0d3)는 버전 14 파일을 이름을 들어 거부합니다: *This session file is version
  14, newer than this Studio reads (versions 6–13). Open it in a newer Studio.*(프로젝트 파일의 항목은 앞에 *Optical waveguide: *).
  그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않습니다. 프로젝트 파일은 버전 1 그대로이며(광학 항목은 버전 14를 읽음), 복구
  기록도 버전 1 그대로입니다. 광학 문서, 어댑터, 서버 응답, 결과, 다중물리 세션(버전 8)은 바뀌지 않습니다.

### 광학 세션 파일(버전 16)

버전 16은 열린 경계 실행이 자기 시간을 담을 수 있는 [버전 14](#광학-세션-파일버전-14)입니다(설계 "Session versions 16 and
17", 수정 A1): 최상위 키, 실행 0~20개, 실행 번호, 압축 필드가 같습니다. 실행 기록은 버전 14의 키에 `digest` 앞의 두 키를 더하며,
둘 다 선택이고 실행의 digest에 들어갑니다:

```json
"duration": 61552,
"timings": {"mesh": 2.24, "solve": 57.352},
```

- **`duration`**은 탭에서 작업 시작부터 결과를 읽기까지의 실제 시간(정수 밀리초)으로, Run study 옆
  [Compute 줄](#첫-광학-해석)이 이미 보이던 시간입니다. 탭이 시작부터 결과까지 따라간 작업에만 담습니다. **Resume**으로 다시
  따라간 작업(Stop waiting이나 새로 고침 뒤)은 그 시간이 탭이 떨어져 있던 시간을 포함하므로 담지 않습니다.
- **`timings`**는 결과의 서버 계산 시간 `{mesh, solve}`(초, 0.001 s로 반올림)로, 결과가 부르는 이름 그대로입니다. 다시 따라간
  실행도 담습니다.
- **시간을 쓰는 곳.** 실행의 시간은 `duration`, 없으면 `mesh + solve`입니다. Compute 줄의 *last such run m:ss*, 군굴절률을 켰을
  때의 어림값(*about N min*), *Recompute Run N's fields · about …*가 이 값을 쓰므로 File › Open, Open project, Restore 뒤에도
  실행을 계산한 탭에서처럼 읽힙니다. 2026-11-26에 잰 값(이 저장소의 컨테이너, 단일 스레드, 페이지처럼 작업을 따라가는 Node
  클라이언트): T18 열린 실행 61.6 s(timings 2.24 + 57.35 s), 군굴절률을 켜면 179.2 s(2.235 + 175.21 s), 어림값 *about 3 min*(3 ×
  61.6 s = 184.7 s, 3.0 % 큼). 실제 시간에는 상태 조회와 결과 내려받기가 들어가며(이 실행들에서 1~2 s), 백그라운드 탭이나 잠든
  기계에서는 길어질 수 있고 잰 그대로 저장합니다.
- **열린 실행만.** 닫힌 실행은 파일에 두 키를 담지 않으므로(실제 시간은 이전처럼 탭에만), 버전 16은 이 Studio가 계산한 열린
  실행이 세션에 있을 때만 씁니다. 그 밖에는 버전 14, 13, 12, 11, 10, 9, 7로 바이트 그대로 씁니다. 이전 버전 파일에 새 닫힌 실행을
  더하면 버전이 그대로이고, 새 열린 실행을 더하면 버전 16이 되며 이전 실행 기록과 digest는 바뀌지 않습니다.
- **거부.** 1 ms~7일의 정수가 아닌 `duration`, 정확히 `mesh` 다음 `solve`이고 각각 0~604,800 s의 수가 아닌 `timings`, 닫힌
  실행의 두 키는 *Run 5: invalid run time.*으로 거부합니다. digest를 새로 계산하지 않고 고친 시간은 *Run 3 changed after it was
  saved (its check value does not match).*, 버전 14 이하 파일에서는 모르는 키입니다(*Run 2: unknown key "duration".*).
- **이전 Studio.** 버전 15까지 읽는 Studio(main c0dbc09)는 버전 16 파일을 이름을 들어 거부합니다: *This session file is version
  16, newer than this Studio reads (versions 6–15). Open it in a newer Studio.*(프로젝트 파일의 항목은 앞에 *Optical waveguide: *).
  그런 파일을 담은 브라우저 복구 기록은 넘겨받지 않습니다(`refusals-v16-c0dbc09.json`). 그러므로 이 Studio가 저장한, 열린 경계
  실행을 담은 세션 파일에는 이 Studio 이상이 필요합니다. 프로젝트 파일과 복구 기록은 버전 1 그대로이고, 광학 문서, 어댑터, 서버
  응답은 바뀌지 않습니다.
- **검사.** `tests/simcase/studio_run_time_format.cjs`(RT1~RT7과 T18-G1, 실제 실행의 고정 파일 `optical-v16-times.json`)와
  작업 공간 브라우저 검사의 T18-G1 단계(그 파일을 File › Open으로 연 뒤 Restore).

### Compare의 모드 짝짓기

Compare는 실행 A와 B의 모드를 장으로 짝지으므로, 설계 사이에 순위가 바뀌어도(예: 코어를 넓혀 두
번째 TE-like 모드가 TM-like 모드를 앞지르는 경우) 한 행은 같은 모드를 잇습니다. 짝짓기는 두 닫힌 실행에서
켜져 있고(열린 실행이 있으면 꺼짐: [열린 경계](#광학-작업-공간의-열린-경계)) 각 행에 순위가 그대로 보입니다.

- **공통 격자.** 두 실행의 메시는 다를 수 있고 각 실행은 자기 중심 샘플만 갖고 있으므로, Studio는 둘을
  한 격자에서 샘플합니다. 두 계산창의 교집합 위의 균일한 셀 중심이고, 간격은 ½ · min(A의 코어 메시,
  B의 코어 메시), 점은 많아야 400 × 400개입니다. 점은 자신을 포함한 삼각형의 중심 E_t = (E_x, E_y)를
  취하며, 한 실행의 어느 삼각형에도 들지 않는 점은 모든 합에서 뺍니다.
- **겹침.** η(a, b) = |Σ_g conj(E_A,a)·E_B,b|² / (Σ_g |E_A,a|² · Σ_g |E_B,b|²)이며, 엔진의 스윕 추적처럼
  가로 장만 씁니다. η는 모드의 임의 위상과 크기에 의존하지 않습니다. 축퇴 쌍([모드 표](#모드-표)처럼
  n_eff 차이 1e-3 이하)은 두 2-모드 공간 사이 주각(principal angle) 코사인 제곱의 평균으로 한 단위로
  짝지으며, 그 Δn_eff는 쌍 평균의 차이입니다. 쌍과 단일 모드의 값은 많아야 0.5이므로 짝지어지지 않습니다.
- **배정.** Studio는 모든 모드 쌍의 η를 계산하고 η 합이 가장 큰 일대일 배정을 고릅니다(모든 배정을
  시도하며, 실행마다 모드는 많아야 8개). η ≥ 0.8이고 η가 그 행과 그 열의 다음으로 큰 값보다 0.1 이상 클
  때 짝을 받아들입니다. 추적기의 기본값 `mode_tracking_threshold`와 `mode_tracking_margin_threshold`입니다.
- **표.** 짝지어진 모드마다 행 하나가 *1 ↔ 1*(쌍은 *1–2 ↔ 1–2*. 접근 가능한 이름은 전체 *A mode 1 ↔ B mode 1*이고
  제목은 겹침과 Δn_eff를 덧붙임)로 시작하고, 양쪽의 편광(낱말과 TE 백분율), 소수 2자리
  겹침, A와 B의 n_eff, Δn_eff (B − A), A 대비 Δ %, 그리고 A와 B의 A_eff(µm²)가 나옵니다(짝지어진 축퇴 쌍은
  두 모드 값의 *mean*을 보이며, 도움말은 각 모드의 값이 쌍 안의 회전까지만 정의된다고 밝힙니다), 그 뒤에 A와 B의
  흡수 손실(*Loss A (dB/cm)*, *Loss B (dB/cm)*)이 짝지어진 행과 짝이 없는 행 모두에 나옵니다:
  저장된 지수에서 얻은 모드 표의 값이며, 짝지어진 쌍은 두 모드 dB/cm의 *mean*이고, 광 어댑터의 재료는
  무손실이라 광학 실행은 *0 dB/cm*입니다. 그 뒤에 *n_g A*와 *n_g B*가 나옵니다(모드 표의 값, 짝지어진 쌍은
  두 모드 값의 *mean*, 실행에 값이 없으면 모드 표의 도움말과 함께 **—**). 머리글은 짧게 묶입니다:
  *Polarization*, *n_eff*, *A_eff (µm²)*, *Loss (dB/cm)*, *n_g*는 각각 **A** 열과 **B** 열 위에,
  *Modes*, *Overlap*, *Δn_eff (B − A)*, *Δ % (of A)*는 한 열 위에 있고, 표 위 줄이 실행 A와 B를 밝힙니다.
  Polarization 칸은 두 줄로, 종류 다음에 비율이 나옵니다(*TE-like* / *98.2 % TE*). 1440 × 900에서는 모든 열이
  표 상자에 들어갑니다. 상자가 더 좁으면(휴대폰) 첫 열은 그대로 보이고 나머지 열은 상자 안에서 옆으로 스크롤되며,
  상자 오른쪽 가장자리의 그림자와 *Scroll sideways for all 14 columns ›* 줄이 숨은 열이 있음을 알립니다.
  페이지는 옆으로 넘치지 않습니다. 짝이 없는
  모드는 *1 ↔ —* 또는 *— ↔ 2*로 시작하고 제목과 접근 가능한 이름이 전체 *A mode 2: no match in B
  (best overlap 0.43, with B mode 2)*이며, Overlap 열에 가장 좋은 겹침을 두 줄로 보이고(*best 0.43 (< 0.8, not matched)*, round 17; 가장 좋은 값이 0.8 이상이지만 다음 값보다 0.1 넘게 크지 않으면 *(margin < 0.1, not matched)*; 규칙 자체는 그대로) Δn_eff를 보이지 않고, 그 뒤에 짝이 없는 B 모드가 이어집니다.
  표 아래: “Matched by field overlap ≥ 0.8 on a common grid. A low overlap means the mode changed shape
  between designs.”
- **장 선택.** *Matched modes*는 짝지어진 쌍을 나열하고(*A mode 1 ↔ B mode 1 · overlap 0.99 · TE-like*,
  A와 B의 편광 낱말이 같으면 한 번, 다르면 *A TE-like, B hybrid*; 닫힌 선택은 창 너비를 채워 쌍 전체가
  보임. 짝지어진
  축퇴 쌍의 각 모드는 *pair, any rotation*), 두 그림과 단면 그래프는 고른 쌍을 보여 줍니다. 짝이 하나도
  없으면 선택이 꺼지고 두 그림은 각 실행의 모드 1을 *not matched*로 표시해 보여 줍니다. 이 선택은 저장하지
  않으므로 세션 파일은 이전과 똑같이 써집니다.
- **코어 모드(36차, C1).** 실행의 안내가 코어 모드라고 부르는 모드(Search near n_eff를 쓴 닫힌 실행의 Results 안내
  *Mode 3 is the core mode: …*, 또는 열린 실행의 *Mode 1 is the core mode: … in the window (PML excluded) …*; 같은 규칙이며
  다른 규칙은 없음)는 Compare에서 *(core)*가 붙습니다: 선택 목록(*A mode 3 (core) ↔ B mode 1 (core) · overlap 0.99 ·
  TE-like*, T18 바로 가기의 닫힌 실행과 열린 실행)과 표의 행 머리. 양쪽이 모두 코어 모드인 행은 쌍 뒤에 표시를 한 번만
  붙여 *3 ↔ 1 (core)*로 읽어, 고정된 Modes 열이 좁게 남습니다(한 줄, 1440 × 900에서 여유 24 px). 접근성 이름과 title은 두
  표시를 모두 지킵니다(*A mode 3 (core) ↔ B mode 1 (core)*). 한쪽만 코어 모드인 행은 그쪽에 표시합니다: *3 (core) ↔ —*,
  *— ↔ 1 (core)*, *3 (core) ↔ 1*. 두 실행의 첫 모드끼리는 짝지어지지 않았지만 코어 모드끼리 짝지어졌으면 표 위에 한 줄
  *Core modes: A mode 3 ↔ B mode 1 · overlap 0.99*가 나옵니다. 첫 모드끼리 짝지어졌거나, 한 실행에 코어 모드가 없거나,
  코어 모드끼리 짝지어지지 않았으면 이 줄은 없습니다. 코어 모드 안내가 없는 실행에는 표시가 붙지 않습니다: 그대로 실행한
  닫힌 실행(가장 높은 n_eff)이나, 창 가장자리에 닿는 형상이 없는 코어만의 Design A/B 실행. 짝짓기, 모드 번호와 순서, 선택
  목록이 처음 보여 주는 쌍, 다른 문구, 값, 파일과 실행 기록은 바뀌지 않습니다.
- **닫힌 코어 검색(37차, D3).** Compare가 모드를 하나도 짝짓지 못하고 닫힌 실행의 안내가 *A · Run 2: its modes are
  mostly in Substrate, which touches the window edge; the core mode was not found.*이며 그 실행에 코어 모드가 없으면(T18에서
  그대로 실행한 닫힌 실행), 안내의 *Open Run 2 in Results* 링크 옆에 그 실행의 형상에 맞는 바로 가기 단추 *Set search near
  2.46 · 4 modes*가 나옵니다(슬래브 경고와 *Slab modes first* 대화 상자와 같은 목표 추정). 누르면 아무것도 실행하지
  않고, *Use this run's inputs*처럼 그 실행의 입력을 현재 입력으로 만들고, 바로 가기를 설정하며(Modes to return은 n_eff
  2.46에 가장 가까운 모드, Modes to find는 4), Model을 엽니다. Messages 줄은 바로 가기의 문구이며, 그런 실행이 있으면
  *No need to run: Run 3 already has these results … Show Run 3*가 뒤따릅니다. Undo는 먼저 Modes to find와 Modes to return을(바로 가기의
  단계), 다음에 그 실행의 입력을(*Use this run's inputs*의 단계) 되돌립니다. 코어
  모드가 있는 실행, 열린 실행, Compare가 모드를 짝지었을 때는 단추가 없습니다. 짝짓기, Compare의 다른 문구, 값, 파일,
  실행 기록과 대화 상자는 바뀌지 않습니다.
- **그림 위의 코어 검색(38차, D4).** 1440 × 900에서는 그림이 Compare의 첫 화면을 채우므로 37차 단추가 보이지 않는
  곳에 있었습니다. 같은 조건(짝지어진 모드가 없고, 닫힌 실행의 모드 1이 가장자리 모드이며 그 실행에 코어 모드가 없음)에서
  이제 Matched modes 도구 막대 바로 아래, 그림 위에 그런 실행마다 한 줄이 나옵니다: *A · Run 2 has no core mode: its modes
  are mostly in Substrate, which touches the window edge.* 37차 단추는 이 줄로 옮겨졌습니다(두 번째 단추는 없음). 단추의
  이름은 실행과 하는 일을 말합니다: *Use Run 2's inputs with search near 2.46 · 4 modes*. 동작(그 실행의 입력, 바로 가기,
  Model 페이지, 실행 없음)과 Messages 줄은 그대로입니다. 설명은 이유 문장과 *Open Run 2 in Results* 링크를 그대로
  지킵니다. Compare를 열면 이전처럼 창이 그림의 가운데 쪽으로 스크롤되지만 이 줄을 넘지 않으므로, 줄과 단추와 그림의
  제목이 첫 화면에 남습니다. 짝짓기, 모드 번호, 값, 파일과 대화 상자는 바뀌지 않습니다.
- **첫 모드(38차, C2).** 보여 주는 쌍이 코어 쌍이고(양쪽 모두 *(core)*가 붙은 코어 모드), 한 실행의 모드 1이 코어
  모드가 아니며, 창 가장자리에 닿는 형상에 대부분 있고(Results의 가장자리 안내), 어떤 짝에도 들지 않으면, 같은 자리인
  Matched modes 도구 막대 아래, 그림 위에 한 줄이 그렇다고 말합니다: *Mode 1 of A · Run 3 is a Substrate mode and matches
  no mode of B; the core modes are A mode 3 ↔ B mode 1.*(T18 바로 가기의 닫힌 실행과 열린 실행). 겹친 모드 묶음은 표에서처럼
  부릅니다(*modes 3–4 (pair)*). 모드 1이 짝지어졌거나, 코어 모드이거나, 가장자리 형상 모드가 아니거나, 보여 주는 쌍이 코어
  쌍이 아니면 이 줄은 없습니다. 표의 *Core modes* 줄(36차)은 바뀌지 않습니다.
- **이전 파일.** 짝짓기는 저장된 샘플만 쓰므로 버전 6·7 세션 파일의 모든 광 실행에서 동작하며 파일에
  아무것도 더하지 않습니다.
- **한계.** η는 조각별 상수인 중심 샘플에서 구하므로, 크기 h인 메시에서 폭 w인 모드는 약 1.2 (h / w)²의
  이산화 오차를 갖습니다(30·25 nm 메시에서 폭 0.4 µm 모드는 약 1.5e-3). 메시를 줄이면 h²로 줄고, 0.8과
  0.1의 판정 간격보다 훨씬 작습니다. 차단에 가까운 모드는 설계 사이에 모양이 바뀔 수 있으며, 그때 낮은
  겹침은 짝을 억지로 만들지 않고 그 사실을 보여 줍니다. 다중물리 Modes 페이지에는 Compare가 없으며 순위를
  그대로 씁니다.

검사는 `tests/simcase/studio_mode_matching.cjs`(두 메시 위 이동한 가우시안을 정확한 겹침과 비교, 격자와
메시 연구)와 `tests/simcase/test_studio_mode_matching.py`(실리콘 스트립과 400 × 400 nm 정사각형 코어의
엔진 실행을 Studio의 짝짓기에 넣음)입니다.

## 범위와 검증

실험적 편집기이며 CAD나 범용 멀티피직스 솔버가 아닙니다. 광 흡수 → 열 → 변형과
형상 피드백은 아직 연결되지 않았습니다. 형상 그림과 결합 카드는 물리 검증의
근거가 아닙니다. 이 UI는 솔버나 수치 합격 기준을 바꾸지 않습니다.
[패키지 개요](overview.md)에 따라 서버는 로컬에서 사용하세요.

저장소 루트에서 관련 검사를 실행합니다.

```bash
node --test tests/simcase/*.cjs
python -m pytest -q tests/simcase/test_studio_workspace.py tests/simcase/test_studio.py
```

작업공간 검사는 버전·조건 협상, 숫자 입력, 편집 이력, 노트북·세션 검증, 장 데이터,
HTTP 자산을 다룹니다. 배포 검사에서도 설치 자산을 복사해 작업공간 JavaScript
검사를 실행합니다. 이 검사는 필수 전체 CI나 독립 물리 검증을 대체하지 않습니다.

## 입력 복구와 재료 검토

유효한 입력 변경은 별도 브라우저 복구 기록에 자동 저장됩니다. 새로고침 후
**Restore recent inputs from this browser**로 교체 확인을 거쳐 복원하며 계산은 실행하지 않습니다.
브라우저 origin별 최신 기록 하나를 탭끼리 공유합니다. 잘못된 중간 입력,
완료된 장 데이터, Undo 이력은 복구하지 않습니다. 자동 복구 기록은 파일 저장
완료로 취급하지 않습니다. 저장소 오류는 파일 저장 대안과 함께 표시합니다.
결과와 비교를 보존하려면 세션 파일을 저장하세요.

광학 Materials에서는 코어에 실리콘/질화규소, 배경에 실리카를 제공합니다.
가져온 미지원 재료는 그대로 표시하고 수정 전 실행을 차단합니다. 광학 재료는
실제 솔버에 전달하며, 개념 미리보기의 지정은 설정 라벨입니다. Study에서 현재
코어 치수와 재료를 확인하고 해당 편집 화면으로 이동할 수 있습니다.

다운로드 요청만으로 브라우저가 디스크에 파일을 저장했다고 확인할 수는 없습니다.
휴대 가능한 백업으로 사용하기 전에 브라우저의 다운로드 완료를 확인하세요. 입력·세션
표시는 마지막 저장/열기 스냅샷 또는 다운로드 요청과의 변경 여부이며, 변경 없음이
다운로드 완료를 보증하지 않습니다. 브라우저 복구는 저장소에 반영된 상태를 별도로 표시합니다.

## 실행·대기 중단·재개

작업 패널은 제출한 치수·재료, 작업 ID, 경과 시간(m:ss), 실행이 푸는 것, 결과 로딩 상태를 표시합니다. 예:
*Computing job 1a2b3c4d · 12:40 · Open boundary · 2 modes · searches near 2.46 and 1.95 · PML check (up to 2 more solves)*, *PML check · mode 1 of 2*.
광학 작업이 계산하는 동안 문구는 이어서 서버가 알리는 단계를 이름합니다(round 25, A5). 엔진이 있는 풀이와 탐색이며,
`simcase.run`의 `on_event`가 낸 최신 `search_started` 이벤트(`GET /api/jobs/{id}`의 `step`, [HTTP API](overview.md#http-api) 참조)에서 옵니다.
단계는 시간 바로 뒤에 옵니다. 예: *Computing job 1a2b3c4d · 1:52 · solve 2 of 3 (group index) · search 1 of 2 · Open boundary · 2 modes · searches near 2.46 and 1.95*.
시간과 단계는 잘리지 않고, 패널에 자리가 모자라면 실행이 푸는 것이 말줄임표로 잘립니다. 시간과 가장 긴 단계가 탭의 한 줄에
함께 들어가지 못하는 곳(661 px 미만, 그리고 옆 패널이 보기 옆에 서는 1001~1279 px)에서는 단계를 보이는 동안 작업 패널이
보기 제목 아래 자기 줄을 차지하고 그 부분들 사이에서 줄을 바꾸므로, 탭은 작업이 도는 동안에만 높아집니다.
실행에 풀이가 둘 이상이면 *solve s of S*(군굴절률이 풀이 2와 3을 더하며 *(group index)*가 붙음), 풀이마다 탐색이 둘 이상이면
*search k of K*(열린 경계의 두 번째 탐색), 둘 다면 둘 다이고, 단계가 모두 하나인 작업(군굴절률 없는 닫힌 실행, 탐색 하나인
열린 실행, PML 검사 작업)이나 단계를 알리지 않는 서버에서는 없습니다. Recompute 작업은
*Recomputing Run 4's fields · about 3 min · solve 2 of 3 (group index) · search 1 of 2*로 읽힙니다.
문구는 시간이 아니라 단계를 셉니다. 풀이의 탐색마다 시간이 다르므로(2026-11-25에 T16과 비슷한 군굴절률 열린 실행이 207.9 s,
탐색 40 s와 26 s) 백분율은 보이지 않습니다. 시간 추정은 실행 계획 줄에 남습니다(*about 3 min*, round 24 B5).
Messages가 이 상태를 모두 되풀이하며 그것을 알리는 유일한 라이브 영역입니다. 작업 패널의 문구는 라이브 영역이 아니므로
화면 낭독기는 상태마다 한 번만 읽습니다(round 25, A6; 전에는 둘 다 갱신마다 알렸음). 작업이 계산하는 동안 Messages는 작업
패널의 문구를 시간 없이 보이고(*Computing job 1a2b3c4d · Open boundary · … · solve 2 of 3 (group index) · search 1 of 2*, 서버가
답하지 않는 동안 *· no answer from the server; still checking*), 문구가 바뀔 때만 씁니다. 화면 낭독기는 시작, 단계마다, 무응답과
그 끝, 작업의 끝을 듣고 시간은 듣지 않습니다(round 25, A5 전에는 시간 때문에 라이브 문구가 대략 1초마다 바뀌었음).
**Stop waiting**은 브라우저의 조회만 중단하며 서버 계산은 계속될 수 있습니다.
**Resume job**은 현재 설계를 수정하거나 같은 탭을 새로고침한 뒤에도 실행 당시
입력에 연결된 같은 작업을 회수합니다. 대기 작업은 입력 자동 복구 및 세션 파일과
별개인 session storage에 기록하며 저장 실패를 알립니다. 서버 실행 식별자가
달라지면 재시작된 서버에서 이전 작업을 재개하지 않습니다.
작업이 사라졌거나 서버가 바뀌었거나 솔버가 실패를 보고하면 **Resume job**을
비활성화합니다. **Detach job**으로 연결을 해제한 뒤 새 계산을 시작하세요.
일시적인 연결 실패라면 같은 작업의 결과 조회를 재개할 수 있습니다.
어느 경우에도 보관된 결과와 현재 모델 입력은 바뀌지 않습니다.

탭당 작업 하나를 추적합니다. 새 계산 전 기존 작업을 재개하거나 **Detach job**으로
연결을 해제하세요. 연결 해제도 서버 계산을 취소하지 않습니다. 서버가 작업이 실행 중이라고 답하는 동안은
얼마나 걸리든 계속 기다립니다(바쁜 컴퓨터에서 열린 경계 계산은 15분쯤 걸릴 수 있음). 서버가 답하지 않을 때만,
즉 상태 요청이 3분 동안 실패하면 *The server has not answered for three minutes. Resume to check this job again.*이
나옵니다. 그때까지 실패한 요청은 0.7초마다 다시 시도하며 패널은 서버가 답하지 않은 시간을 덧붙입니다. 요청 실패는 기존 결과를 교체하지 않고 중단 후
늦게 도착한 응답은 무시합니다. 완료 비율을 추측하지 않고 경과 시간을 표시합니다.
서버 계산 취소와 서버 작업의 영구 저장은 아직 없습니다. 서버 재시작이나 탭 종료
전 완료된 세션을 파일로 저장하세요.

## 장 샘플 조회

Results 또는 Compare에서 그림 내부를 클릭하거나 x/y 좌표(nm)를 입력하고
**Inspect point**를 누릅니다. 십자 표시와 수치는 모델 입력과 같은 nm 물리 좌표를 사용하고, 장·메시·단면
그림의 축도 nm이며 눈금은 둥근 값에 놓입니다. 세션 파일은 이 위치를 µm 단위 양 문자열로 그대로 보관합니다. Compare는
두 메시의 같은 위치를 조회합니다. 값은 해당 위치를 포함하는 삼각형의 정규화된
저장 중심 샘플이며 보간한 점별 장 값이 아닙니다. 삼각형 번호와 중심 좌표를 함께
표시하고, 메시 밖이면 샘플이 없음을 알립니다. 공유 경계에서는 마지막으로 그린
삼각형을 일관되게 선택하고 퇴화한 셀은 제외합니다.

모드·성분 변경 시 그림과 같은 벡터 정규화 기준으로 값을 갱신합니다.
**Clear point**는 표시를 지웁니다. 조회 위치는 뷰 상태이며 세션 JSON과 브라우저 노트북 복구에
저장합니다. 장 PNG에는 선택한 표시와 좌표를 포함합니다. 이 조회는
수렴 검증이나 물리적인 절대 장 크기를 의미하지 않습니다.

## 실행 이름과 결과 보존

**Run name**에 최대 80자 이름을 입력하고 Enter를 누르거나 입력란을 벗어나면 선택한 실행에
이름이 붙습니다. 이름을 붙이면 실행이 고정되며, 입력란 아래 안내에 그렇게 적혀 있습니다.
이름은 **Runs** 목록·비교·세션 JSON·CSV에 포함되며 실행 당시 입력과 장 데이터를 바꾸지 않습니다.
Runs 목록은 각 실행을 이름, 크기, 파장, 완료 시각으로 표시하고, 작업 id·출처·simcase 버전·입력
변경 번호는 Results의 **Run details**에 있습니다. **Export this run**은 선택한 결과와 원래 입력만
포함한 독립 세션 파일을 내보냅니다.
여섯 실행 한도에서 고정하지 않은 오래된 결과가 제외되기 전에 개별 보존할 수 있습니다.
저장 표시(헤더와 하단)는 세션 변경과 입력만 저장한 파일을 구분합니다. 입력 파일·브라우저 draft
저장은 결과 노트북을 저장한 것으로 표시하지 않으며, 개별 결과 내보내기도 전체
노트북을 저장한 것으로 처리하지 않습니다. **Export field PNG**는 Results 그림을 그리므로
Compare에서는 사용할 수 없고, 버튼 아래 문구가 Results에서 실행을 열라고 안내합니다.

실행 취소는 설계 입력에 적용합니다. 텍스트 입력 밖에서 Ctrl/Cmd+Z로 되돌리고
Ctrl/Cmd+Shift+Z 또는 Ctrl+Y로 다시 실행합니다. 텍스트 필드는 기본 텍스트 편집을
유지합니다. 실행 이름과 비교 선택은 세션 메타데이터이며 입력 Undo 대상이 아닙니다.

## 메시 미리보기와 활성 인터페이스

광학 모델에서 **Mesh → Generate mesh**를 누르면 모드 계산 없이 기존 서버 메시
생성기를 호출합니다. 실제 삼각형과 영역 색, 노드·요소 수, 최소각, 평균 품질을
표시합니다. Full window 또는 Core region을 선택하며 nm 축에 x/y 동일 축척을
사용합니다. 설계를 바꾸면 이전 메시를 남기되 이전 입력이라고 표시하고 명시적
재생성 시 갱신합니다. 생성 실패는 마지막 정상 미리보기를 보존합니다.
미리보기는 탭에만 보관하고 세션 JSON에 저장하지 않습니다. 광학 실행은 같은 입력
계약으로 메시를 다시 생성하므로 메시 재사용이나 수렴 인증으로 해석하지 않습니다.

광학 전용 트리는 Geometry, Materials, Optical modes, Mesh, Study를 표시하고, 실행이 생기면 *Results · run N*
그룹(N은 보이는 실행)을 더해 Results를 여는 *Runs · N of 6*과, 실행이 둘 이상이면 Compare를 여는 *Compare*를
보여 줍니다. 6은 실행 목록의 안내(*Up to six runs are kept*)가 밝히는 실행 한도이며 둘 다 같은 상수에서 옵니다.

모든 모델의 모델 빌더는 *Model tree*라는 이름의 ARIA 트리입니다. 그룹 제목(*Component 1*, *Physics*,
*Analysis*; 다중물리 모델은 *Couplings*, *Study*, 마지막 실행의 결과)은 그룹을 열고 닫는 수준 1의 트리 항목이고,
그 노드는 수준 2(결과 페이지 포함), 다른 노드 아래의 노드(재료, 반복 단계)는 수준 3이며, 두 항목이 같은 이름을 갖지
않습니다. 노드는 그 설정이나 페이지가 보일 때만 고른 것으로 표시됩니다(`aria-selected`): Results에서 광학 트리는
*Runs*를, 다중물리 트리는 보이는 결과 페이지를 표시하며, Compare에서 광학 트리는 *Compare*를(그 페이지에서는
트리가 숨겨짐) 표시하고 다중물리 트리는 아무것도 표시하지 않습니다. 트리의 탭 정지는 고른 노드 하나입니다(트리에 초점이 있는 동안에는 화살표가 옮김). **Up**과 **Down**은 보이는 항목 사이를,
**Home**과 **End**는 처음과 끝으로 옮기고, **Enter**나 **Space**는 노드를 고르거나(클릭과 같음) 그룹을 열고
닫으며, **Right**는 그룹을 열거나 그 안으로, **Left**는 그룹을 닫거나 노드에서 한 수준 위의 부모 항목으로 옮깁니다.
Connections에서는 결합 인터페이스가 없음을 알리고 애플리케이션 선택으로 연결합니다.
예전 입력 파일이 여는 개념 미리보기는 더 넓은 설정 트리를 유지하며 아무것도 실행하지 않습니다. Heated silicon waveguide는 따로 실행할 수 있는 모델입니다.

## 광학 작업 흐름 안내

Geometry, Materials, Mesh, Study, Results 단계 막대는 현재 입력을 기준으로
잘못된 입력, 실행 불가, 대기 작업, 이전 입력의 메시/결과를 구분합니다.
메시 미리보기는 선택 사항이며 Run은 자체 메시를 생성합니다. Ready to run은
입력/연결 상태이고 수치 검증이나 수렴 인증이 아닙니다. Run complete는 보관 결과 중 하나가
현재 입력과 정확히 같다는 뜻입니다. Results는 현재 입력과
일치하는 보관 결과가 있으면 가장 최근 것을 엽니다. 단계 이동은 솔버를 실행하지
않고 이전 결과도 유지합니다. Results 단계는 Results 화면에서만 강조되고 Compare에서는
강조되지 않습니다. 보고 있는 실행의 입력이 현재 입력과 다르면 Results 단계는 *Current inputs differ from this run*을
일반 글자색으로 보여 줍니다: 문제가 아니라 정보입니다. 하단 Study sequence 줄은 일반 텍스트이며, 노드 선택은 단계 막대와 모델 트리로 합니다.

접속 상세, 입력 복구, 레이아웃 도움말은 펼칠 수 있는 패널에 모았습니다.
접속 실패 시 패널이 자동으로 열립니다. 숫자 오류 설명은 입력 필드 이름과 분리했고,
단계 상태가 갱신되어도 키보드 포커스를 유지합니다. 이 단계 안내는 광학 애플리케이션에
표시됩니다.

## 제출 문서 점검과 내보내기

Study → Check inputs는 공개 문서 검증 API를 호출하며 메시 생성이나 계산을
시작하지 않습니다. 보고서는 입력 스냅샷과 서버 식별자를 보존하며, 입력 변경 또는
다른 서버 연결 후에는 이전 근거로 표시합니다. 보고서는 이전의 자유 문장 notes 대신 서버가 돌려준
코드 있는 진단(심각도·코드·경로·메시지: 오류·경고·안내)을 모두 보여 줍니다. 통신 실패 시 이전 보고서와 새 오류를
함께 유지합니다. 문서 수용은 재료 정확도·메시 수렴·솔버 정확도 인증이 아니며,
Run은 별도로 캡처한 문서를 다시 검증합니다.

Export solver JSON은 실제 simcase `openphysics: "0.3"` 입력(기하는 nm `length_unit`, 다른 길이는
양 문자열)을 내보냅니다. simcase Python/CLI API로 읽을 수 있고, workspace 프로젝트/세션
형식이나 계산 결과는 아닙니다. 펼칠 수 있는 문서에도 같은 내용이 보이며, 잘못된
편집 입력이 있으면 마지막 유효 입력을 표시하고 내보내기를 차단합니다.

서버는 이 요청을 원시 바이트로 읽습니다. 숫자는 쓴 자릿수를 유지하고, 중복 키·`NaN`·`Infinity`·
UTF-8이 아닌 텍스트·짝 없는 서러게이트 이스케이프가 든 문자열은 코드와 함께 거부합니다.
workspace의 validate, mesh, run 요청에는 연결한 서버 식별자가 포함됩니다.
재시작되거나 교체된 서버는 모델 해석/작업 시작 전에 오래된 요청을 거부하며, 기존 작업은
다른 서버 프로세스로 이동하지 않습니다. Run이 재시작된 서버를 만나면 페이지가 곧바로 새 서버에
다시 연결하고 Run을 다시 누르라고 안내합니다. 입력과 보관한 결과는 그대로입니다. 서버에 아예
연결할 수 없으면 그 이유와 함께 Run이 꺼지고, 페이지가 3초마다 다시 확인하다가 같은 주소로
Studio를 다시 켜면 저절로 다시 연결합니다. **Check connection**으로 언제든 다시 시도할 수
있습니다. 식별자 query가 없는 기존 클라이언트 API는 유지됩니다.

## 단면 그래프

Results와 Compare의 Line profile and CSV를 펼쳐 가로(y 고정) 또는 세로(x 고정)
단면을 선택하고 고정 좌표를 nm로 입력한 뒤 Show profile을 누릅니다. 비교하는 두
실행은 같은 선과 0–1 상대 척도를 사용하되 각 모드의 max|E| 정규화 분모는 유지합니다.
모드/성분을 바꾸면 그래프도 갱신합니다. 단면 설정은 뷰 상태이며 세션과 브라우저 노트북 복구에
저장합니다.

각 계단 구간은 해당 삼각형에 저장된 중심 값을 표시합니다. 장 보간·평활화·절대
광파워 추정은 수행하지 않으며, Compare에서는 *Matched modes*에서 고른 쌍을 보여 줍니다. 공유/겹친 경계는 마지막으로 그린 삼각형을
따르며 메시가 없는 구간은 연결하지 않습니다. CSV(`studio-profile.csv`)에는 작업·출처·후보·성분·
축, 고정 좌표, 구간 시작/끝, 삼각형 번호, 중심 좌표, 정규화 값을 기록하며, 모든 양의 열은
`name [unit]` 머리글과 SI 값입니다(`fixed_coordinate [m]`, `start [m]`, `end [m]`,
`centroid_x [m]`, `centroid_y [m]`, `relative_amplitude [1]`). 패널의 입력과 표시는 나노미터입니다. 구간 끝점 한 점의 값에 대해
별도 point probe와 같다고 주장하지 않습니다.

정사각형의 정확한 가로/세로 구간, 역방향 삼각형, 중첩, 빈 영역 기준을 시험했습니다.
실제 비교 CSV 구간은 복소 벡터 norm과 삼각형 내부 좌표를 독립 검산했습니다.

## 노트북 자동 복구

탭에 계산 또는 가져온 결과가 생기면 유효 입력·선택·이름 변경을 브라우저
IndexedDB에 보관합니다. 현재 입력, 최대 여섯 완료 실행, 이름, 비교 및 장 보기
설정을 포함합니다. 연속 변경은 묶고 저장은 순서대로 수행하며, 세션 파일에 실행이 없는 동안 저장 표시는
브라우저 사본의 상태(*updating browser recovery*, *kept for recovery in this browser*,
*browser recovery unavailable*)를, 세션 파일이 생기면 그 파일을 보여 줍니다. round 17부터 복구를 할 수 없으면
까닭을 알 때 까닭과 할 일을 밝힙니다: 고른 실행과 고정한 실행이 장과 함께 16 MiB를 넘으면(열린 실행이 물리 창만 보존하기 전에는 기판 위 스트립의
고정한 열린 실행 둘이 각각 13.4 MB로 넘었습니다. 지금 그런 실행은 3.9 MB입니다) *browser recovery unavailable: session over 16 MiB · File › Save keeps your work*,
브라우저가 공간 부족으로 쓰기를 거부하면 *browser recovery unavailable: this browser’s storage is full · File ›
Save keeps your work*입니다. round 18부터 Messages도 복구가 꺼질 때마다 한 번 알립니다: *Browser recovery is off: this
session is over 16 MiB. File › Save keeps your work.* 또는 *Browser recovery is off: this browser’s storage is full.
File › Save keeps your work.*(실행 결과 메시지가 있으면 같은 줄 뒤에). 빈 새 탭은 기존 노트북을
지우지 않습니다.

새로고침 후 시작 화면의 **Continue where you left off** 상자(작업마다 버튼 하나, 오래된 사본은 **Earlier copies in this
browser (N)** 아래; 모델 카드는 *Kept in this browser · N runs · Restore at the top of the page*라고만 밝힘), 또는
Workspace tools → **Restore last session from this browser**로 세션을 복원합니다. 전체 기록을 검증한 후 기존 교체 확인창을 표시하며, 결과는 새 계산이
아닌 `recovered`로 표기합니다. 입력 Undo 이력은 새로 시작하고 파일/세션을 저장할
때까지 미저장 상태를 유지합니다. 솔버는 실행하지 않습니다. 입력만 복구하는 기능과
대기 작업 복구는 별도입니다.

복구하지 않고 새 작업을 시작해도 저장된 세션은 버리지 않습니다. 페이지를 연 뒤 첫 자동
저장이 저장돼 있던 세션을 이전 세션 목록으로 옮깁니다(최신순, 최대 세 개). 이 저장은 보기, 고른 실행,
Compare 선택과 실행의 출처를 빼고 비교해 세션을 한 번만 둡니다(이전에는 세션 파일을 열거나 복구하면 모든
실행의 출처가 바뀌어, 새 페이지의 첫 저장이 같은 실행의 저장된 사본을 또 하나의 이전 세션으로 남겼습니다). 쓰는 세션이 저장된 세션과 같으면(같은 파일을 다시 열었을 때) 저장된
기록을 옮기지 않고 바꾸며, 둘 중 어느 것의 이전 사본(탭이 다른 모델로 갔다 돌아온 뒤 바뀌지 않은
모델을 다시 저장할 때)도 지웁니다. 남은 사본은 목록이 숨깁니다. 브라우저 복구는 목록을 위해 노트북을 연 세션 파일의 이름도 보관합니다. **Restore earlier
session from this browser**가 각 세션의 모델, 실행 수, 실행 이름과 시각을 보여 주고, 같은 교체 확인창을 거쳐 복구합니다. 이전
세션을 복구하면 다음 저장 때 지금 세션이 이전 세션으로 남습니다.

[세션 버전 12](#광학-세션-파일버전-12)부터 두 모델의 기록은 탭의 프로젝트에 이름이 있으면 그 이름도 브라우저 전용
선택 키 `project: {name, from}`으로 담습니다(`name`은 프로젝트 이름 규칙을 따르고, `from`은 파일 이름에서 온 이름이면
`file`, Rename으로 정한 이름이면 `user`). 이름 없는 프로젝트에는 쓰지 않고, 잘못된 값은 무시하며, 기록은 버전 1
그대로입니다(이전 Studio는 이 키를 무시). 복원은 기록이 프로젝트 파일(`savedFile.projectName`, 둘 다 있으면 이쪽이
우선)을 밝히지 않을 때 이를 씁니다: 프로젝트는 프로젝트 파일 없이 그 이름을 받으므로 File › Save는 그 이름의 파일
(`both-models.json`)을 제안하고 묻습니다. 다음 변경까지 헤더는 파일 없이 연 기록이면 *both-models · recovered from this
browser · not saved to a file · kept for recovery in this browser*, 연 프로젝트 파일과 더는 같지 않은 기록이면 *both-models ·
recovered from this browser · changed since both-models.json, not saved · kept for recovery in this browser*(round 23, E5, HQ
결정 2026-11-24-openphysics-studio-round23-choices: 전에는 여기서도 파일이 없었던 것처럼 *not saved to a file*였음)이고,
기록이 연 프로젝트 파일과 아직 같았으면 *both-models · recovered
from this browser · as opened from both-models.json · kept for recovery in this browser*입니다. 프로젝트 파일을 밝힌
기록은 전과 같고(*… · both-models.json · saved …*), 이름 없는 이전 기록도 전과 같습니다(*Untitled project · …*).
다음 변경 뒤에도 파일에서 온 기록(같았든 아니든)의 프로젝트는 모든 복구 상태에서 그 파일을 밝힙니다: *both-models ·
changed since both-models.json, not saved · updating browser recovery*, *… · kept for recovery in this browser*,
*… · kept for recovery in this browser without the fields of Run 6*(round 24, B2: 전에는 상태 표시줄의 *Changed since
session file both-models.json* 옆에서 *not saved to a file*였음). 파일 없이 연 기록은 보통 헤더이고(*both-models · not
saved to a file · …*), 자기 프로젝트 파일이 있는 프로젝트는 그 말을 씁니다(*… · both-models.json · changed since opened ·
…*). 두 기록의 프로젝트 이름이 다른 쌍 복원은
추가 메시지 없이 더 새 기록의 이름을 씁니다.

최신 스냅샷은 같은 브라우저 origin의 한 건이며 탭 간 공유됩니다. 저장할 때 같은 데이터베이스
트랜잭션 안에서 이전에 읽은 revision을 확인합니다. 이 탭을 열거나 복구한 뒤 다른
탭이 저장했다면 해당 기록을 덮지 않고 자동 저장을 중단합니다. Save session으로
현재 탭을 파일에 보관한 뒤 Restore last session from this browser로 최신 노트북을 검토·복구하세요.
검토 취소나 Retry recovery storage로 이 보호를 우회하지 않습니다.

현재 탭의 노트북을 유지하려면 **Use current notebook for recovery**를 선택하고
기존 복구본과 현재 결과 수를 검토한 뒤 명시적으로 교체하세요. 현재 입력·결과·Undo는
그대로 유지하며 가져오기나 계산을 하지 않습니다. 읽을 수 없는 복구 기록도 교체할 수
있습니다. 양쪽 노트북을 보존하려면 먼저 Save session으로 파일을 저장하세요. 검토 중
작업공간 변경·저장 진행·다른 탭의 새 저장이 발생하면 교체하지 않고 재검토를 요구합니다.
용량/데이터베이스 오류는 이 기능으로 해결되지 않으므로 파일에 보관하세요. 빈 노트북으로
완료된 복구본을 교체할 수 없습니다.

Studio 업데이트
후 이전 버전 탭은 새로고침하세요. 이전 실행 코드는 공유 기록을 덮을 수 있습니다.
백업 보관함은 아니며 용량/트랜잭션 실패 시 이전 완료 기록을
유지하며 Retry recovery storage로 최신 요청 상태를 재시도합니다. 대기/저장 중에
탭을 닫으면 최근 변경을 잃을 수 있습니다. 브라우저 데이터 삭제·비공개 모드·다른
포트에서는 복구할 수 없을 수 있으므로 Save session / Export this run으로 파일을
보관하세요. 세션 16 MiB/결과 여섯 개 한도를 유지하며 잘못된 입력 초안, Undo 이력,
메시와 사전 점검 보고서는 포함하지 않습니다. probe·단면 위치는 포함합니다.


복구 업데이트를 예약할 때 입력·실행 메타데이터·선택·보기 상태를 캡처합니다. 이후
모델을 편집하거나 빈 세션을 열어도 이미 예약한 스냅샷의 내용은 바뀌지 않습니다.
큰 결과 배열은 읽기 전용으로 유지하고 지연 시간 뒤 직렬화하므로 입력할 때마다
장 배열 전체를 복사하지 않습니다.

### 브라우저 복구의 3D 모델(저장소와 캡처)

결정 2026-11-29(선택지 C1)에 따라 3D 모델은 같은 데이터베이스(`openphysics-studio-notebook`
버전 1, 저장소 `snapshots`, 업그레이드 없음)에 자기 키로 보관됩니다. `model3d`(최신 기록)와
`model3d-earlier`(최대 세 개, 최신순)입니다. 광학·다중물리 복구는 `latest`와 `earlier`만 읽고
쓰며, 3D 저장소는 자기 두 키만 건드립니다(`workspace-model3d-recovery.mjs`:
`model3dRecoveryStore`는 `keys: {latest: 'model3d', earlier: 'model3d-earlier'}`를 준
`indexedNotebookStore`이고, 이 선택 사항이 없으면 저장소는 그대로입니다). 이전 기록으로의 이동,
`sessionKey` 비교, 쓰기 트랜잭션 안의 `recovery-conflict` 검사는 다른 모델과 같습니다. 기록은
오늘의 키를 가진 버전 1이고(`page` 없음), 세션은 Save가 쓰는 3D 세션 텍스트 그대로
(`writeModel3dSession(document, null, records)`, [3D 모델 세션](#3d-모델실험적))이므로 SHA-256이
프로젝트 항목의 digest와 같습니다. 파일 형식은 바뀌지 않습니다.

16 MiB(16,777,216바이트)를 넘으면 `model3dRecoveryText`는 텍스트가 들어가는 동안 맵을 남깁니다.
Results에 보이는 실행이 먼저, 그다음 나머지를 최신순으로 남기며, 들어가지 않는 첫 맵부터는 각
실행을 `thermal-steady3d-run-v1`의 값만 형식(`maps: "not kept"`, 맵에서 얻은 `counts:
{surface_nodes, surface_triangles}`, `document`, `document_sha256`, `values`, `mesh`는 그대로)으로
씁니다. 실행 경로의 `/record?maps=not kept`가 쓰는 형식과 같습니다. 머리글에 쓸 수 있도록 맵을
뺀 실행의 이름을 돌려줍니다(*kept for recovery in this browser without the maps of Run 1*). 값만
형식으로도 한도를 넘으면 아무것도 쓰지 않습니다(`recovery-over-limit`). CAD 실행(정상 열, 과도 열, 전기, 줄 발열, 구조, 1차와 2차)은 그 실행 경로의 `maps: "not kept"` 기록처럼 값만 씁니다. `field`와 `surface`가 없고(여러 메시 실행의 다른 메시에서도), 나뉜 표면 때문에 3이던 `analysis_adapter`는 2입니다. 더 새 세션 버전의(또는 이
Studio가 읽지 못하는) 3D 기록은 제안하지 않으며, 페이지가 그 기록을 채택하지 않으므로 검토 전에는
자동 저장이 그 기록을 바꾸지 않습니다. `recoveryReadGate`는 추가로 기다릴 읽기 목록(`['model3d']`)을
선택적으로 받으며, 없으면 예전처럼 두 읽기만 기다립니다.

맵이 없는(값만) 실행은 위치를 문서 구성 요소의 길이 단위로 보이고(전에는 모델의 단위와 관계없이
µm로 보였습니다) *Recompute this run to show its surface map.*이라고 알립니다.

**탭의 쓰기(R2).** 광학·다중물리용 옆의 둘째 자동 저장이, 프로젝트에 3D 모델이 있고 그 모델이 열린 뒤 실행이나 확정된
편집이 있을 때 3D 기록을 씁니다. 방금 연 카드나 실행 없이 연 파일은 아무것도 쓰지 않으며, 3D 항목에 실행이 있는
프로젝트 파일은 곧바로 씁니다. 확정된 문서 변경(편집, Undo, Redo, *Use this run's inputs*), 실행의 보관이나 삭제,
Replace와 그 Undo, 파일 쓰기나 열기, 프로젝트 이름 바꾸기 0.7초 뒤에 묶어서 차례로 씁니다. 해석되지 않는 칸의 초안은
확정되지 않으므로 아무것도 쓰지 않습니다. Replace와 File › Open은 먼저 저장된 기록을 이전 사본으로 남기도록 표시합니다.
기록은 위의 세션에 프로젝트 파일(`savedFile`, 또는 `openedFile`과 `openedCurrent`)과 프로젝트 이름을 함께 담습니다.
3D 모델이 보이고 파일에 저장되지 않은 동안 바닥글은 *3D model · not saved to a file · kept for recovery in this
browser*로 읽히며(쓰는 동안 *· updating browser recovery*, 쓸 수 없으면 *· browser recovery unavailable*), 저장된
경우에는 예전처럼 *3D model saved in the project file*입니다. **Workspace tools › Restore 3D model from this browser**는
먼저 이 탭의 남은 쓰기를 끝내고 기록을 다시 읽은 뒤 File › Open이 3D 세션을 여는 것처럼 엽니다. 서버 검사가 돌고 메시나
실행은 시작하지 않으며 Undo는 복원한 문서에서 시작합니다. Messages는 *Restored Via in a layer stack (3D heat) (2 runs)
from this browser, not recomputed.*라고 알립니다. **Open in a new tab**으로 연 탭(`?fresh=1`)은 3D 기록을 읽지도,
제안하지도, 쓰지도 않으며(*This tab was opened for one 3D model: it offers no browser recovery and keeps none.*), 네
키는 바이트 그대로입니다.

**여러 탭(R2b).** 다른 모델처럼, 탭의 첫 3D 쓰기는 저장된 기록을 이전 사본(`model3d-earlier`)으로 남기고, 다른 탭이 그
사이에 기록을 바꾼 탭의 다음 쓰기는 거부되어(`recovery-conflict`) 아무것도 쓰지 않습니다. 그 탭의 바닥글은 *3D model ·
not saved to a file · browser recovery changed in another tab*로 읽힙니다. **Workspace tools › Use this tab's 3D model for
recovery**는 2D 검토의 말에서 *notebook*을 *3D model*로 바꾸어 보여 주고(*Replace browser recovery?*, *This replaces the
shared 3D recovery snapshot for this browser and server address. Save either 3D model to a session file first if you need
both. Current inputs, results and Undo stay in this tab.*, 그다음 *Stored recovery*, *Replace with*, *Current inputs and
Undo · Kept*, *Other tabs · Their next automatic save will detect this replacement*), **Replace browser recovery**는 이 탭의
3D 모델을 씁니다. **Keep stored recovery**는 *Browser recovery replacement cancelled. Both 3D models kept.*라고 알립니다.
**Retry 3D recovery**는 다시 쓰기를 시도합니다. 다른 탭이 바꾼 뒤에는 이 검토가 기록을 바꿀 때까지 다시 거부됩니다. 광학·다중물리의 충돌은 따로입니다.

**16 MiB 한도를 넘을 때(R2c).** 기록이 일부 실행의 맵을 뺄 때(위) 바닥글이 그 실행을 밝힙니다: *3D model · not saved to a
file · kept for recovery in this browser without the maps of Run 1*. Messages는 어느 실행을 빼든 같은 한 줄로 한 번
*결과 지도를 보관하려면 프로젝트를 저장하세요. 브라우저 복구본은 실행의 값만 보관합니다.*라고 알립니다(13차 전에는 실행
이름을 넣어, 새 실행마다 다시 알렸습니다). 탭은 모든 맵을 그대로 가지고 기록만 일부를 빼며, 맵 없이 복원된 실행은 *Recompute this run to show its surface
map.*라고 말합니다. 2026-12-06 측정(RC8, `tools/studio_browser/model3d_recovery_browser.mjs`): 6.4 µm의 카드 1 실행 열
개, Run 10을 보일 때 Run 1의 맵만 빠집니다.

**Library의 제안(R3).** 다시 불러온 뒤 *Continue where you left off* 상자는 탭에 3D 모델이 없을 때(광학 실행이 있어도)
3D 기록을 따로 된 작업으로 제안합니다: **Restore from this browser: Via in a layer stack (3D heat) · 2 runs · Run 1, Run 2**
(실행이 없으면 *· no runs*). 광학·다중물리 조각 뒤에 놓이고, 상자에 그런 조각이 없을 때만 주 버튼이며, 아래에 같은 설명
줄이 붙습니다(예: *Kept in this browser T · same as study.json, saved F*, 또는 *· newer than study.json, saved here F*).
이전 3D 사본은 다른 것과 함께 *Earlier copies in this browser (N)* 아래에 놓입니다. 보관된 기록의 3D 카드에는 *Kept in this
browser · 2 runs · Restore at the top of the page*라고 적힙니다. 상자는 다른 두 읽기처럼 3D 읽기도 기다리므로
(`recoveryReadGate(['model3d'])`) 처음 제안이 최종입니다. 복원은 Workspace tools › Restore 3D model from this browser처럼
기록을 열고, 탭은 그 기록을 이어받습니다: 다음 쓰기는 그 기록을 이전 사본으로 남기지 않고 바꿉니다. 2D 복원처럼 기록이 저장된
프로젝트 파일도 함께 돌아오므로, 편집한 뒤의 제안은 *newer than study.json, saved here F*로 읽힙니다. **Not now**는 상자를
닫고, 3D 카드를 고르면 카드의 문서가 열립니다. 아무것도 지우지 않으며, 기록은 이 페이지의 첫 3D 쓰기가 이전 사본으로 옮길
때까지 제안됩니다. Replace의 질문은 이제 *Browser recovery keeps its last copy; Library › Continue where you left off
brings it back.*입니다. `?fresh=1` 탭은 아무것도 제안하지 않습니다.

## 기준 실행 고정

실행에 이름을 붙이면 고정되어 새 실행이 교체하지 않습니다. 별도의 Pin 버튼은 없으며 **Unpin this run**으로
해제하고, Run name에서 Enter를 누르면 이름 붙은 실행을 다시 고정합니다. 새 결과는
고정하지 않은 가장 오래된 실행을 교체하며 총 여섯 개 한도는 유지합니다. 여섯 개
모두 고정하면 하나를 해제할 때까지 Run을 차단하되 문서 점검과 메시 미리보기는
허용합니다. 고정 상태는 세션·브라우저 복구·실행 표 CSV에 저장하며 입력·장·입력 Undo
이력을 바꾸지 않습니다. 같은 작업을 재조회해도 기존 이름과 고정 상태를 유지합니다.
보관 실패 시 이전 노트북과 선택 결과는 그대로 유지합니다. 고정은 파일 백업이
아니므로 브라우저 데이터를 지우기 전에 파일로 내보내세요.

## 모델을 교체하지 않고 실행 가져오기

Results/Compare → **Add runs from file (inputs unchanged)**에서 세션 파일 또는 **Export this run**으로 내보낸 개별 실행 파일을 읽습니다.
추가·일치·교체될 비고정 실행 수를 검토한 뒤 적용합니다. 추가한 실행은 파일 순서대로 탭의 가장 큰 실행 번호 다음부터
번호를 받고, 번호가 바뀌면 메시지가 밝히며(*Added Run 2 and Run 4 of design-b.json as Run 9 and Run 10.*), 이미 탭에
있는 작업은 탭의 번호를 유지합니다([버전 12](#광학-세션-파일버전-12)). 현재 모델 입력과 입력 Undo는
보존하고 가져온 선택 결과를 보관 결과와 비교합니다. 새 결과는 `imported`로 표시합니다.
입력과 노트북을 모두 교체하려면 Open session을 사용합니다.

작업 ID가 같은 경우 입력·설정·유효 굴절률·장 배열·서버 버전이 일치해야 기존 이름,
고정 상태, 출처를 유지하며 재사용합니다. 내용이 충돌하면 전체 가져오기를 거부합니다.
가져오는 실행과 고정 기준 결과를 여섯 개 한도에 맞추려고 조용히 버리지 않습니다.
한도를 넘으면 기준 고정을 해제하거나 개별 실행 파일(**Export this run**)을 내보내 가져오세요. 검토 후에는
현재 노트북의 오래된 비고정 실행이 교체될 수 있습니다. 대기 작업이 있으면 실행
가져오기를 차단합니다.

선택 화면이 갱신되어도 트리·형상·재료·실행 조작의 키보드 포커스를 유지합니다.
확인 대화상자가 열려 있으면 입력 Undo/Redo 단축키가 뒤의 모델을 변경하지 않습니다.
광학 PEC 경계를 선택하면 해당 경계 이름을 광학 인터페이스 속성 위에 유지합니다.

단면 패널을 열면 해당 선이 현재 보기 범위 안에 있을 때 각 장 그림에 주황 점선으로
표시합니다. 장 그림이 코어 주변 보기여도 단면 그래프는 전체 계산 영역을 사용합니다.
Export profile PNG에는 축·정규화·모드·단면 위치·작업 ID·형상·재료·출처를 포함하며,
장 PNG에도 활성 단면 위치를 표기합니다. 비교 실행 제목이 여러 줄로 바뀌어도 두
그림의 좌표 행을 나란히 유지합니다.

세션 뷰 메타데이터에 probe 좌표/표시 여부와 단면 방향/고정 좌표/펼침 상태도
보존합니다. 좌표는 `"0.15 um"` 같은 양 문자열이며 단위 없는 숫자는 거부합니다.
이 설정은 모델 수정 번호를 바꾸거나 솔버를 실행하지 않습니다.
해당 선택 필드가 없는 세션은 (0, 0.15) µm의 숨긴 probe와 y=0.15 µm의
접힌 가로 단면을 기본으로 복원합니다. 잘못되거나 영역 밖인 저장 뷰 값은 현재
입력·결과를 변경하기 전에 가져오기 전체를 거부합니다.


파일·세션·브라우저 복구 읽기는 하나의 최신 요청을 공유합니다. 새 선택이나 취소는
이전의 대기 중 읽기와 뒤늦은 오류를 무효화합니다. 읽는 동안 입력·보기·실행 이력·작업
상태가 바뀌면 소스를 다시 선택하세요. 교체 확인창에는 소스·이전/새 치수·코어 재료·
결과 수·Undo 동작을 표시합니다. 확인 시 작업공간 상태를 다시 검사하므로 검토 중
계산이 완료돼도 오래된 확인창으로 새 결과를 조용히 버리지 않습니다.
Add runs from file은 계속 현재 모델 입력을 유지합니다.

## 설치된 물리

상태줄의 Workspace tools 옆에 있고 리본의 **Physics → Installed**로도 여는(Escape로 닫음)
**Installed physics**(설치된 물리)는 Studio와 함께 설치된
물리 공급자([물리 공급자](providers.md))를 나열합니다. 각 공급자의 이름·버전·배포판·상태·
물리 종류를 보여 주며 내장 공급자(`openphysics-fem`, 배포판 `simcase`)가 맨 앞에 옵니다.
불러오지 못한 공급자는 *Unavailable*(사용 불가)로 표시하고, 그 오류를
`simcase.providers.providers()`가 보고한 그대로 보여 줍니다(예:
`ImportError: No module named 'my_physics'`). 다른 공급자와 내장 물리는 계속 동작합니다.
목록은 패널을 열 때 `GET /api/providers`에서 읽습니다.

목록은 데이터일 뿐입니다. 공급자가 준 문자열은 모두 텍스트로 표시하며(2000자보다
긴 문자열은 표시할 때 자릅니다), 페이지는 공급자의 코드(JavaScript나 HTML)를 절대
불러오지 않습니다. 이 경로는 위 항목과 종류 이름만 보내고, 그 밖의 manifest 내용과
entry point 대상은 보내지 않습니다. 오류 텍스트는 `providers()`가 보고한 그대로
보내므로 가져오기에 실패한 모듈 같은 파일 이름이 들어 있을 수 있습니다. Studio는
기본적으로 이 컴퓨터에만 제공됩니다([패키지 개요](overview.md) 참고). 목록 자체를 읽지
못하면 패널에 그렇게 표시하고 자세한 내용은 서버 로그에 남깁니다.
이 패널은 작업공간 capability 계약을 바꾸지 않습니다(지금은 모드 1–8개 실행 때문에
`/api/workspace/capabilities/v8`).
설치된 공급자를 아직 작업공간의 물리로 제공하지는 않으며, 이 목록은 설치 상태만 보여 줍니다.

검사: `tests/simcase/test_studio_providers.py`(내장 공급자만, 주입한 공급자, 사용 불가
공급자, 목록 실패, 빈·긴·악의적 문자열이 든 경로 출력을 배포된 페이지 모듈이 읽는지)와 `tests/simcase/studio_workspace_providers.cjs`(이스케이프와 응답 계약).
