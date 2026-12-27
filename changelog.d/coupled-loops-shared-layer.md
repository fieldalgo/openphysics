# Changed

## English

- `galerkin`, `simcase`: **four coupled loops run in the coupling layer, with unchanged results.** The loop of
  the multiphysics document and the three loops of Studio's CAD studies (steady and transient conduction and
  heat, heat and structure) moved, as they were written, into internal modules of `galerkin.coupling`
  (`fixed_point`, `picard`); `simcase` hands in every solve and words its own failures. Internal only: no
  number, record, default, message or public name changes, and they remain separate algorithms with their own
  stopping tests ([the execution line](docs/architecture.md#the-execution-line)).

## 한국어

- `galerkin`, `simcase`: **연성 반복 넷이 연성 층에서 돌고, 결과는 그대로입니다.** 다중물리 문서의 반복과
  Studio CAD 연구의 반복 셋(정상과 과도의 전도·열, 열·구조)을 쓰인 그대로 `galerkin.coupling`의 내부
  모듈(`fixed_point`, `picard`)로 옮겼습니다. 풀이는 `simcase`가 넘기고 실패 문구도 `simcase`가 만듭니다.
  내부 변경입니다. 수치, 기록, 기본값, 문구, 공개 이름은 바뀌지 않으며, 멈춤 판정이 서로 다른 별개의
  알고리즘으로 남습니다([실행 선](architecture.md#실행-선)).
