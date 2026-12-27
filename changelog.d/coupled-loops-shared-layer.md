# Changed

## English

- `galerkin`, `simcase`: **four coupled loops run in the coupling layer, with unchanged results.** The loop of
  the multiphysics document and the three loops of Studio's CAD studies (steady and transient conduction and
  heat, heat and structure) moved, as they were written, into internal modules of `galerkin.coupling`
  (`fixed_point`, `picard`); `simcase` hands in every solve and still reports non-convergence with its own
  errors. Internal only: no number, record, default, message or public name changes, and they remain separate
  algorithms, not one (the two conduction-and-heat loops share a stopping test; the other two have their own).
  The line check now holds 11 functions outside the layer that relax an iterate themselves (15 before), and
  the entry in this release that calls both coupled Joule loops simcase's describes them before this change
  ([the execution line](docs/architecture.md#the-execution-line)).

## 한국어

- `galerkin`, `simcase`: **연성 반복 넷이 연성 층에서 돌고, 결과는 그대로입니다.** 다중물리 문서의 반복과
  Studio CAD 연구의 반복 셋(정상과 과도의 전도·열, 열·구조)을 쓰인 그대로 `galerkin.coupling`의 내부
  모듈(`fixed_point`, `picard`)로 옮겼습니다. 풀이는 `simcase`가 넘기고, 수렴하지 못했을 때의 오류도 여전히
  `simcase`의 것입니다. 내부 변경입니다. 수치, 기록, 기본값, 문구, 공개 이름은 바뀌지 않으며, 하나가 아니라
  별개의 알고리즘으로 남습니다(전도·열 반복 둘은 멈춤 판정이 같고 나머지 둘은 저마다 다릅니다). 선 검사가
  붙잡는 «층 밖에서 반복값을 스스로 완화하는 함수»는 이제 11개입니다(전에는 15개). 이 릴리스에서 연성 Joule
  반복 둘을 simcase의 것이라고 적은 항목은 이 변경 전의 모습입니다([실행 선](architecture.md#실행-선)).
