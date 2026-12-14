# Added

## English

- `simcase`: **Pre-registered acceptance cases for CAD parameter sweeps, comparison and export (stage 6c).** Before the version 12 sweeps, comparisons and exports are written, 17 cases fix what they must do: a bar's resistance and extension swept over its length and a slab's heat swept over its thickness, exact for linear tetrahedra; sweeps over a material property, a condition value and a held temperature that keep one mesh and scale exactly; sweep points equal to ordinary runs bit for bit, and refused points recorded as ordinary runs refuse them without stopping the sweep; comparisons of a model with itself and with a stiffer copy, and the comparisons the contract refuses; the mesh export read back by an independent MSH reader and by gmshio, and the CSV tables read back to the same numbers; measured cost, same-environment reruns and the worker's notices. Independent MSH, VTU, PVD and CSV readers are checked on hand-written files. All cases are registered and not run until the stage 6c tracks wire them. [CAD parameter sweeps, comparison and export acceptance](docs/packages/simcase/cad_sweep_acceptance.md).

## 한국어

- `simcase`: **CAD 매개변수 훑기, 비교, 내보내기(6c단계)의 수용 사례를 미리 등록했습니다.** 버전 12의 훑기, 비교, 내보내기를 작성하기 전에 17개 사례로 해야 할 일을 정합니다: 길이로 훑은 막대의 저항과 늘음, 두께로 훑은 평판 통과 열은 선형 사면체에 정확; 재료 성질, 조건 값, 유지 온도의 훑기는 메시 하나를 유지하며 정확히 비례; 훑기 점은 보통 실행과 비트 단위로 같고, 거부된 점은 보통 실행이 거부하는 그대로 기록되며 훑기를 멈추지 않음; 자기 자신과 더 뻣뻣한 사본과의 비교, 계약이 거부하는 비교; 독립 MSH 판독기와 gmshio로 다시 읽는 메시 내보내기, 같은 숫자로 읽히는 CSV 표; 측정 비용, 같은 환경 재실행, 작업기 고지. 독립 MSH, VTU, PVD, CSV 판독기는 손으로 쓴 파일로 확인합니다. 모든 사례는 6c단계 트랙이 연결할 때까지 등록 상태로 실행되지 않습니다. [CAD 매개변수 훑기, 비교, 내보내기 수용 기준](packages/simcase/cad_sweep_acceptance.md).
