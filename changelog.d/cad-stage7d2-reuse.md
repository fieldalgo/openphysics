# Added

## English

- `simcase.studio`: **a CAD run reuses what an edit left valid (CAD stage 7d-2).**
  - **What is kept:** besides the kept meshes, the server keeps the results of the parts that feed another part one way. These are the electric part of a `joule` study without a table of σ, and the electric and heat parts of a `thermo_structural` study whose heat is not in a coupled loop, with the field transfers between their meshes.
  - **Keys and budget:** each result is kept under a key of what that part reads, in the server's memory, at most 1 GB besides the four meshes, and the least recently used is dropped first.
  - **Equality:** a run that takes a kept result gives the same record as a full recompute, byte for byte apart from `run` and `measured`.
  - **The record:** `measured.reuse` names the keys, what was reused with the seconds it saved, and what was recomputed and why (`no_entry`, `upstream`, `check_failed`, `not_kept` or `disabled`).
  - **Full recompute:** a run or sweep request with `"reuse": false` reuses nothing.
  - **Failures:** a kept entry that fails its check is recomputed, so reuse never fails a run.

  See [the CAD support page](docs/packages/simcase/cad_support.md) and [stage 7d-2](docs/packages/simcase/cad_stage7d2.md).

## 한국어

- `simcase.studio`: **CAD 실행이 편집이 바꾸지 않은 것을 다시 씁니다(CAD 7d-2단계).**
  - **보관하는 것:** 서버는 보관된 메시 말고도, 다른 부분을 한 방향으로만 먹이는 부분의 결과를 보관합니다. 그런 부분은 σ 표가 없는 `joule` 연구의 전기 부분, 그리고 열이 결합 루프에 들지 않은 `thermo_structural` 연구의 전기·열 부분이며, 그 메시들 사이의 필드 전달도 포함합니다.
  - **키와 한도:** 각 결과는 그 부분이 읽는 것으로 만든 키로 서버 메모리에 보관합니다. 메시 네 개 말고 최대 1 GB이고, 가장 오래 쓰지 않은 것부터 버립니다.
  - **동등성:** 보관된 결과를 가져온 실행은 `run`과 `measured`를 빼면 전체 재계산과 바이트까지 같은 기록을 냅니다.
  - **기록:** `measured.reuse`에 키, 재사용한 것과 그로 아낀 초, 다시 계산한 것과 그 까닭(`no_entry`, `upstream`, `check_failed`, `not_kept`, `disabled`)을 적습니다.
  - **전체 재계산:** 실행이나 훑기 요청에 `"reuse": false`를 주면 아무것도 재사용하지 않습니다.
  - **실패 처리:** 검사를 통과하지 못한 보관 항목은 다시 계산하므로, 재사용 때문에 실행이 실패하지 않습니다.

  [CAD 지원 범위](packages/simcase/cad_support.md)와 [7d-2단계](packages/simcase/cad_stage7d2.md)를 보세요.
