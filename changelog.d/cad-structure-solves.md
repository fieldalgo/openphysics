# Added

## English

- Studio CAD: **structural and thermo-structural study runs** (CAD document version 11, draft). A run checks supports, loads, symmetry faces and elastic properties in the contract's order, solves the heat of the run first (steady, or a named transient heat or Joule study at its end time), then static linear elasticity on every body, and saves a `cad-structural-v1` record: reactions per support, loads, the force balance, the overlap of each separated pair, per-body displacement, von Mises and principal stresses, the load and stress work, and the displacement and stress fields. A part free to move is refused with the motions it leaves free. A bar in tension, a pressure on symmetry planes, a free and a held heated bar and two separated blocks heated into each other match their closed forms to 1e-9. A separated block moved rigidly by its supports is refused by the work check for now (an open item of the contract).

## 한국어

- Studio CAD: **구조·열-구조 스터디 실행**(CAD 문서 버전 11 초안). 실행은 지지, 하중, 대칭면, 탄성 물성을 계약 순서대로 검사하고, 먼저 열을 풉니다(정상 열, 또는 이름 붙인 과도 열·줄 발열 스터디의 끝 시각). 그다음 모든 바디에서 정적 선형 탄성을 풀어 `cad-structural-v1` 기록을 남깁니다. 기록에는 지지별 반력, 하중, 힘 평형, 떨어진 쌍마다 겹침, 바디별 변위·von Mises·주응력, 하중 일과 응력 일, 변위·응력 장이 들어갑니다. 움직일 수 있는 부분은 자유로 남은 운동과 함께 거부합니다. 인장 막대, 대칭면 위 압력, 자유·구속 가열 막대, 가열로 서로 겹치는 떨어진 두 블록이 닫힌 해와 1e-9 안에서 맞습니다. 지지가 강체로 옮기는 떨어진 블록은 당분간 일 검사에서 거부됩니다(계약의 열린 항목).
